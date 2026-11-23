#!/usr/bin/env python
"""Phase C (pn), version 2: Fe K line search with EACH INTERVAL'S OWN CONTINUUM SHAPE free (data and simulations).

Why: pn_fek_scan.py froze Shallow to Persistent's shape x 1.04. A small high-energy slope difference then appeared
as an absorption "line" at the band edge (7.8 keV). Here:
  * band 0.7-10 keV (no line candidate sits at the band edge); blind grid 5.5-8.5 keV, sigma = 0 and 0.1 keV;
  * Persistent and Shallow each get their own XSPEC best-fit continuum, TBabs(gal, fixed) * TBabs(loc) *
    (bbodyrad + powerlaw): loc N_H, kT, bb norm, Gamma, pow norm free per interval (10 parameters);
  * in every line fit (data and fakes) these 10 parameters are refitted together with the line, using the
    linearised model  mu = mu_0 + sum_k p_k dmu/dtheta_k  (derivatives from XSPEC, central differences). The
    corrections are small (the baseline is each interval's own best fit), so the linearisation is accurate;
    it is checked against full non-linear XSPEC fits (mode `validate`);
  * W-stat (background profiled per bin), numpy, identical to XSPEC (pn_fek_scan.wstat, validated).
The Gaussian is shared by the two intervals (same photon flux), norm may be negative.

Modes:  validate | scan | targeted | limits | simulate N SEED | significance
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import norm as gauss

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "xspec_cli"))
import xspec  # noqa: E402
from pn_fek_scan import wstat  # noqa: E402  (validated against XSPEC)

OBS = "0865600201"
PN = REPO / "products" / OBS / "pn"
OUT = PN / "xspec" / "fek_freecont"
# background choice (`--bkg X` anywhere on the command line):
#   own     : RAWX 2-4, time-matched to each interval (Phase A default)
#   eclipse : the SOURCE columns during eclipse totality (same detector columns as the source; 3.8 ks; leak ~0.5%)
#   pooled  : RAWX 2-4 over the whole observation (81 ks; same columns as `own`, less Poisson noise)
BKG = "own"
if "--bkg" in sys.argv:
    _i = sys.argv.index("--bkg")
    BKG = sys.argv[_i + 1]
    del sys.argv[_i:_i + 2]
# Instrumental-line nuisance terms (default on; `--noinst` turns them off). The RAWX 2-4 background columns sit at the
# CCD edge and carry more instrumental Ni/Cu/Zn line emission than the source columns (Phase C check: 8.2-8.5 keV,
# 6.1 +- 0.7 vs 3.7 +- 0.6 in the source columns during totality), which over-subtracts and fakes absorption at
# 7.8-8.4 keV. Unresolved Gaussians at the pn instrumental-line energies, one free norm each (either sign), shared by
# the two intervals (the mismatch is per unit exposure), are refitted in the data and in every simulation. The blind
# grid then stops at 7.3 keV, below the first instrumental line (Ni Ka 7.47).
INST = "--noinst" not in sys.argv
if not INST:
    sys.argv.remove("--noinst")
INST_E = (7.47, 8.04, 8.26, 8.63, 8.90, 9.57)     # Ni Ka, Cu Ka, Ni Kb, Zn Ka, Cu Kb, Zn Kb
OUT = OUT / f"{'inst' if INST else 'noinst'}_{BKG}"
BKG_FILE = {"own": "pn_bkg_{iv}.fits", "eclipse": "pn_source_Eclipse.fits", "pooled": "pn_bkg_spectrum.fits"}[BKG]
xspec.Xset.chatter = 0
xspec.Xset.logChatter = 0
xspec.Xset.abund = "lpgp"
xspec.Fit.statMethod = "cstat"   # W-stat with background loaded
xspec.Fit.query = "yes"
GAL_NH = 0.183
BAND = (0.7, 10.0)
GRID = np.round(np.arange(5.50, (7.3 if INST else 8.5) + 1e-4, 0.05), 3)
SIGMAS = (0.0, 0.1)
C_KMS = 299792.458
FE = {"Fe XXV He-a": 6.700, "Fe XXVI Ly-a": 6.966}
VELS = np.arange(-5000, 1001, 250)          # km/s, negative = blue-shift (outflow)
CONT_PARS = (2, 3, 4, 5, 6)                 # loc nH, kT, bb norm, Gamma, pow norm
PNAMES = {2: "loc_nh", 3: "bb_kT", 4: "bb_norm", 5: "pow_gamma", 6: "pow_norm"}
DCHI = 2.706


def wbins(S, B, ts, tb, mc):
    """Per-bin W-stat contributions (2*W per bin), same formula as pn_fek_scan.wstat."""
    sh = np.broadcast_shapes(np.shape(mc), np.shape(S))
    return wstat(*(np.broadcast_to(x, sh)[..., None] for x in (S, B, ts, tb, mc)))


# ----------------------------------------------------------------------------------------------- XSPEC side
def setup():
    cont = json.loads((PN / "xspec" / "Persistent" / "continuum.json").read_text())
    xspec.AllData.clear()
    xspec.AllModels.clear()
    os.chdir(PN / "spec")
    xspec.AllData("1:1 pn_source_Persistent_grp.pha 2:2 pn_source_Shallow_grp.pha")
    for i, iv in ((1, "Persistent"), (2, "Shallow")):
        s = xspec.AllData(i)
        s.response = f"pn_rmf_{iv}.rmf"
        s.response.arf = f"pn_arf_{iv}.arf"
        s.background = BKG_FILE.format(iv=iv)
        s.ignore(f"**-{BAND[0]} {BAND[1]}-**")
    xspec.AllData.ignore("bad")
    m1 = xspec.Model("TBabs*TBabs*(bbodyrad+powerlaw+gaussian" + "+gaussian" * (len(INST_E) if INST else 0) + ")")
    m2 = xspec.AllModels(2)
    if INST:                                  # nuisance lines: fixed energy, unresolved, norm either sign, shared
        for k, e in enumerate(INST_E):
            m1(10 + 3 * k).values = e
            m1(10 + 3 * k).frozen = True
            m1(11 + 3 * k).values = 0.0
            m1(11 + 3 * k).frozen = True
            m1(12 + 3 * k).values = [0.0, 1e-6, -1.0, -1.0, 1.0, 1.0]
            m1(12 + 3 * k).frozen = False
    v = {1: GAL_NH, 2: cont["loc_nh"]["value"], 3: cont["bb_kT"]["value"], 4: cont["bb_norm"]["value"],
         5: cont["pow_gamma"]["value"], 6: cont["pow_norm"]["value"], 7: 6.7, 8: 0.0, 9: 0.0}
    for i, x in v.items():
        m1(i).values = x
        m1(i).frozen = i not in CONT_PARS
    m1(9).values = [0.0, 1e-6, -1.0, -1.0, 1.0, 1.0]
    m1(9).frozen = True
    for i in CONT_PARS:
        m2(i).untie()
        m2(i).frozen = False
    xspec.Fit.nIterations = 1000
    best = None
    for start in range(3):                    # a few restarts; keep the best
        if start:
            for m in (m1, m2):
                m(5).values = m(5).values[0] + (0.05 if start == 1 else -0.05)
                m(3).values = m(3).values[0] * (1.05 if start == 1 else 0.95)
        xspec.Fit.perform()
        xspec.Fit.perform()
        w = xspec.Fit.statistic
        if best is None or w < best[0] - 1e-6:
            best = (w, [[m(i).values[0] for i in CONT_PARS] for m in (m1, m2)])
    for m, vals in zip((m1, m2), best[1]):
        for i, x in zip(CONT_PARS, vals):
            m(i).values = x
    xspec.Fit.perform()
    for k in range(len(INST_E) if INST else 0):
        m1(12 + 3 * k).frozen = True
    return m1, m2


class Data:
    def __init__(self):
        from astropy.io import fits
        self.m1, self.m2 = setup()
        self.W_xspec = xspec.Fit.statistic
        self.groups = []
        for g in (1, 2):
            s = xspec.AllData(g)
            hs = fits.open(s.fileName)[1].header
            hb = fits.open(s.background.fileName)[1].header
            ts, tb = s.exposure, s.background.exposure
            ratio = hs["BACKSCAL"] / hb["BACKSCAL"]
            self.groups.append(dict(S=np.array(s.values) * ts, B=np.array(s.background.values) * tb / ratio,
                                    ts=ts, tbeff=tb / ratio, n=len(s.values)))
        self.n1 = self.groups[0]["n"]
        self.cont = [{PNAMES[i]: m(i).values[0] for i in CONT_PARS} for m in (self.m1, self.m2)]
        for m in (self.m1, self.m2):
            for i in CONT_PARS:
                m(i).frozen = True
        self.base = self.folded()
        self.C = self.cont_templates()

    def folded(self):
        return np.concatenate([np.array(xspec.AllModels(1).folded(1)) * self.groups[0]["ts"],
                               np.array(xspec.AllModels(2).folded(2)) * self.groups[1]["ts"]])

    def cont_templates(self):
        """dmu/dtheta for the 5 continuum parameters of each interval, scaled to a 1% (or 0.01 for Gamma)
        parameter change so the coefficients are O(1)."""
        rows, self.cont_step = [], []
        for m in (self.m1, self.m2):
            for i in CONT_PARS:
                x0 = m(i).values[0]
                h = 0.01 if i == 5 else 0.01 * abs(x0)
                m(i).values = x0 + 0.5 * h
                up = self.folded()
                m(i).values = x0 - 0.5 * h
                dn = self.folded()
                m(i).values = x0
                rows.append(up - dn)
                self.cont_step.append(h)
        return np.array(rows)

    def template(self, e, sig, eps=1e-4):
        self.m1(7).values = e
        self.m1(8).values = sig
        self.m1(9).values = eps
        f = self.folded()
        self.m1(9).values = 0.0
        return (f - self.base) / eps

    def nuis_template(self, k, eps=1e-4):
        par = self.m1(12 + 3 * k)
        x0 = par.values[0]
        par.values = x0 + eps
        f = self.folded()
        par.values = x0
        return (f - self.base) / eps

    def arrays(self):
        g0, g1 = self.groups
        S = np.concatenate([g0["S"], g1["S"]])
        B = np.concatenate([g0["B"], g1["B"]])
        ts = np.concatenate([np.full(g0["n"], g0["ts"]), np.full(g1["n"], g1["ts"])])
        tb = np.concatenate([np.full(g0["n"], g0["tbeff"]), np.full(g1["n"], g1["tbeff"])])
        return S, B, ts, tb, self.base.copy()


# ----------------------------------------------------------------------------------------------- numpy fitting
def newton(S, B, ts, tb, mu0, D, p0=None, iters=80, tol=1e-7):
    """Minimise W over p for mu = mu0 + p @ D, for many problems at once.
    mu0: (T, n) or (n,);  D: (T, K, n) or (K, n).  Returns p (T, K) and W (T,).
    Damped Newton, per-bin W derivatives by central differences, Jacobi preconditioning, step halving."""
    D = np.asarray(D)
    if D.ndim == 2:
        D = D[None]
    mu0 = np.broadcast_to(mu0, (D.shape[0], D.shape[2]))
    T, K, n = D.shape
    p = np.zeros((T, K)) if p0 is None else p0.copy()

    def stat(pp):
        mu = mu0 + np.einsum("tk,tkn->tn", pp, D)
        bad = (mu <= 0).any(axis=1)
        w = wbins(S, B, ts, tb, np.maximum(mu, 1e-12)).sum(axis=1)
        return np.where(bad, np.inf, w), mu

    w, mu = stat(p)
    for _ in range(iters):
        h = 1e-4 * np.maximum(mu, 1e-2)
        wp = wbins(S, B, ts, tb, mu + h)
        wm = wbins(S, B, ts, tb, np.maximum(mu - h, 1e-12))
        w0 = wbins(S, B, ts, tb, mu)
        d1 = (wp - wm) / (2 * h)
        d2 = np.maximum((wp - 2 * w0 + wm) / h ** 2, 0.0)
        g = np.einsum("tn,tkn->tk", d1, D)
        H = np.einsum("tn,tkn,tln->tkl", d2, D, D)
        sc = np.sqrt(np.maximum(np.einsum("tkk->tk", H), 1e-300))
        Hs = H / sc[:, :, None] / sc[:, None, :] + 1e-10 * np.eye(K)
        step = -np.linalg.solve(Hs, (g / sc)[..., None])[..., 0] / sc
        lam = np.ones(T)
        done = np.zeros(T, bool)
        for _h in range(30):
            wn, mun = stat(p + lam[:, None] * step)
            ok = wn <= w + 1e-12
            done |= ok
            if done.all():
                break
            lam = np.where(done, lam, lam * 0.5)
        wn, mun = stat(p + np.where(done, lam, 0.0)[:, None] * step)
        dw = w - wn
        p = p + np.where(done, lam, 0.0)[:, None] * step
        w, mu = wn, mun
        if np.all(dw < tol):
            break
    return p, w


class Fitter:
    def __init__(self, D: Data):
        self.D = D
        self.S, self.B, self.ts, self.tb, self.mu0 = D.arrays()
        self.C = D.C
        self.n_cont = len(D.C)
        if INST:
            self.C = np.vstack([D.C] + [D.nuis_template(k)[None, :] for k in range(len(INST_E))])
        # move the expansion point to the full baseline fit (continuum + nuisance terms), so data and fakes are
        # fitted around the same model and the truth of the simulations is the real baseline
        p, _ = self.baseline()
        self.p_base = p
        self.mu0 = self.mu0 + p @ self.C
        # continuum parameters at the expansion point (template k = dmu/dtheta * h_k, so dtheta = p_k h_k)
        self.cont = []
        for j, c in enumerate(D.cont):
            self.cont.append({PNAMES[i]: c[PNAMES[i]] + p[5 * j + k] * D.cont_step[5 * j + k]
                              for k, i in enumerate(CONT_PARS)})

    def design(self, L):
        """L: (T, nl, n) line templates -> (T, nl + n_nuisance, n) design matrix (line amplitudes first)."""
        L = np.asarray(L)
        return np.concatenate([L, np.broadcast_to(self.C, (L.shape[0],) + self.C.shape)], axis=1)

    def baseline(self, S=None, B=None, mu0=None):
        S = self.S if S is None else S
        B = self.B if B is None else B
        mu0 = self.mu0 if mu0 is None else mu0
        p, w = newton(S, B, self.ts, self.tb, mu0, self.C)
        return p[0], w[0]

    def fit_lines(self, L, S=None, B=None, mu0=None, chunk=64):
        S = self.S if S is None else S
        B = self.B if B is None else B
        mu0 = self.mu0 if mu0 is None else mu0
        ps, ws = [], []
        for i in range(0, len(L), chunk):
            p, w = newton(S, B, self.ts, self.tb, mu0, self.design(L[i:i + chunk]))
            ps.append(p)
            ws.append(w)
        return np.concatenate(ps), np.concatenate(ws)


def blind_bank(D):
    L, lab = [], []
    for sg in SIGMAS:
        for e in GRID:
            L.append(D.template(float(e), sg)[None, :])
            lab.append((float(e), sg))
    return np.array(L), lab


def targeted_bank(D):
    return np.array([[D.template(6.700 / (1 + v / C_KMS), 0.0), D.template(6.966 / (1 + v / C_KMS), 0.0)]
                     for v in VELS])


def summarise_blind(a, dW, lab):
    rec = {}
    for sg in SIGMAS:
        msk = np.array([lb[1] == sg for lb in lab])
        for sign, mm in (("em", a > 0), ("abs", a < 0)):
            sel = msk & mm
            if sel.any():
                i = np.where(sel)[0][np.argmax(dW[sel])]
                rec[f"{sg}_{sign}"] = (float(dW[i]), lab[i][0], float(a[i]))
            else:
                rec[f"{sg}_{sign}"] = (0.0, None, 0.0)
    return rec


def targeted_stat(p, dW):
    """max dW over velocities among fits with at least one absorption line (same definition as version 1)."""
    absn = (p[:, 0] < 0) | (p[:, 1] < 0)
    if not absn.any():
        return 0.0, None
    i = np.where(absn)[0][np.argmax(dW[absn])]
    return float(dW[i]), (int(VELS[i]), float(p[i, 0]), float(p[i, 1]))


def cont_density(c, e):
    """Unabsorbed bbodyrad + powerlaw photon flux density at e keV (ph cm^-2 s^-1 keV^-1)."""
    bb = 1.0344e-3 * c["bb_norm"] * e ** 2 / np.expm1(e / c["bb_kT"])
    return bb + c["pow_norm"] * e ** -c["pow_gamma"]


# ----------------------------------------------------------------------------------------------- modes
def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "validate"
    OUT.mkdir(parents=True, exist_ok=True)
    if mode == "significance":
        return significance()
    D = Data()
    F = Fitter(D)
    W0 = wstat(F.S, F.B, F.ts, F.tb, F.mu0)
    pb, Wb = F.baseline()
    print(f"bins {len(F.S)} ({D.n1} + {len(F.S) - D.n1});  baseline W: numpy {W0:.3f}  XSPEC {D.W_xspec:.3f}  "
          f"numpy after continuum refit {Wb:.3f}")
    for name, c in zip(("Persistent", "Shallow"), F.cont):
        print(f"   {name:10s} " + "  ".join(f"{k} {v:.4g}" for k, v in c.items()))

    if INST:
        print("   instrumental-line nuisance norms (ph/cm2/s): " + ", ".join(
            f"{e:.2f} {D.m1(12 + 3 * k).values[0] + x:+.2e}" for k, (e, x) in enumerate(zip(INST_E, F.p_base[F.n_cont:]))))
    if mode == "validate":
        res = []
        for e, sg in ((6.70, 0.0), (6.97, 0.0), (6.40, 0.1), (7.80, 0.0), (7.80, 0.1)):
            L = D.template(e, sg)[None, None, :]
            p, w = F.fit_lines(L)
            # XSPEC: line norm + all 10 continuum parameters free, non-linear
            nuis0 = [D.m1(12 + 3 * k).values[0] for k in range(len(INST_E) if INST else 0)]
            for m in (D.m1, D.m2):
                for i in CONT_PARS:
                    m(i).frozen = False
            for k in range(len(nuis0)):
                D.m1(12 + 3 * k).frozen = False
            D.m1(7).values, D.m1(8).values = e, sg
            D.m1(9).values = [float(p[0, 0]), 1e-6, -1.0, -1.0, 1.0, 1.0]
            D.m1(9).frozen = False
            xspec.Fit.perform()
            wx, ax = xspec.Fit.statistic, D.m1(9).values[0]
            # restore the baseline
            D.m1(9).values = 0.0
            D.m1(9).frozen = True
            for k, x in enumerate(nuis0):
                D.m1(12 + 3 * k).values = [x, 1e-6, -1.0, -1.0, 1.0, 1.0]
                D.m1(12 + 3 * k).frozen = True
            for m, c in zip((D.m1, D.m2), D.cont):
                for i in CONT_PARS:
                    m(i).values = c[PNAMES[i]]
                    m(i).frozen = True
            print(f"  line {e:.2f} keV sigma {sg}: numpy norm {p[0, 0]:+.3e} dW {Wb - w[0]:6.3f} | "
                  f"XSPEC (non-linear, continuum free) norm {ax:+.3e} dW {D.W_xspec - wx:6.3f}")
            res.append({"E": e, "sigma": sg, "np_norm": float(p[0, 0]), "np_dW": float(Wb - w[0]),
                        "xs_norm": ax, "xs_dW": D.W_xspec - wx})
        (OUT / "validate.json").write_text(json.dumps({"W_numpy": W0, "W_xspec": D.W_xspec, "lines": res,
                                                       "continuum": D.cont}, indent=1))
        return

    if mode == "scan":
        L, lab = blind_bank(D)
        p, w = F.fit_lines(L)
        dW = Wb - w
        rows = [{"E_keV": e, "sigma_keV": sg, "dW": float(d), "norm": float(x)} for (e, sg), d, x in zip(lab, dW, p[:, 0])]
        (OUT / "scan.json").write_text(json.dumps({"baseline_W": Wb, "continuum": F.cont, "nuisance": [D.m1(12 + 3 * k).values[0] for k in range(len(INST_E) if INST else 0)],
                                                   "rows": rows}, indent=1))
        for k, v in summarise_blind(p[:, 0], dW, lab).items():
            print(f"  {k:8s}: max dW {v[0]:.2f} at {v[1]} keV (norm {v[2]:+.2e})")
        return

    if mode == "targeted":
        L = targeted_bank(D)
        p, w = F.fit_lines(L)
        obs = targeted_stat(p, Wb - w)
        print(f"targeted Fe XXV + Fe XXVI absorption: max dW {obs[0]:.2f} at (v, norm25, norm26) = {obs[1]}")
        (OUT / "targeted.json").write_text(json.dumps({"dW": obs[0], "best": obs[1]}, indent=1))
        return

    if mode == "limits":
        return limits(D, F, Wb)

    if mode == "simulate":
        nsim = int(sys.argv[2]) if len(sys.argv) > 2 else 500
        seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
        rng = np.random.default_rng(1000 + seed)
        Lb, lab = blind_bank(D)
        Lt = targeted_bank(D)
        m = F.mu0 / F.ts
        t = F.ts + F.tb
        d = np.sqrt((t * m - F.S - F.B) ** 2 + 4 * t * F.B * m)
        fb = (F.S + F.B - t * m + d) / (2 * t)                     # profiled background rate (truth)
        sims, t0 = [], time.time()
        for k in range(nsim):
            Ss = rng.poisson(F.mu0 + F.ts * fb).astype(float)
            Bs = rng.poisson(F.tb * fb).astype(float)
            _, wbase = F.baseline(Ss, Bs)                           # continuum refitted (10 parameters)
            pb_, wb_ = F.fit_lines(Lb, Ss, Bs)
            rec = summarise_blind(pb_[:, 0], wbase - wb_, lab)
            pt_, wt_ = F.fit_lines(Lt, Ss, Bs)
            rec["targeted"] = targeted_stat(pt_, wbase - wt_)[0]
            rec["base_shift"] = float(wstat(Ss, Bs, F.ts, F.tb, F.mu0) - wbase)
            sims.append(rec)
            if (k + 1) % 25 == 0:
                print(f"   {k + 1} sims  ({(time.time() - t0) / (k + 1):.2f} s each)", flush=True)
        (OUT / f"sims_seed{seed}_n{nsim}.json").write_text(json.dumps(sims))
        return
    raise SystemExit(f"unknown mode {mode}")


def limits(D, F, Wb):
    """90% (dW = 2.706) limits on Fe XXV / Fe XXVI line flux and EW, continuum profiled (10 parameters).
    Each line alone (unresolved), at rest and at each velocity of the targeted window."""
    out = []
    expo = np.array([g["ts"] for g in D.groups])
    for name, e0 in FE.items():
        for v in VELS:
            e = e0 / (1 + v / C_KMS)
            t = D.template(e, 0.0)
            p, w = F.fit_lines(t[None, None, :])
            a_best, w_best = float(p[0, 0]), float(w[0])

            def prof(a):
                _, wa = newton(F.S, F.B, F.ts, F.tb, F.mu0 + a * t, F.C)
                return float(wa[0]) - (w_best + DCHI)
            step = max(abs(a_best), 1e-6)
            hi = a_best + step
            while prof(hi) < 0:
                step *= 2
                hi = a_best + step
            a_em = brentq(prof, a_best, hi, xtol=1e-10)
            step = max(abs(a_best), 1e-6)
            lo = a_best - step
            while prof(lo) < 0:
                step *= 2
                lo = a_best - step
            a_abs = brentq(prof, lo, a_best, xtol=1e-10)
            de = np.array([cont_density(c, e) for c in F.cont])
            dmean = float(np.sum(de * expo) / expo.sum())          # exposure-weighted continuum density
            ew = lambda a: a / dmean * 1e3                          # noqa: E731  eV
            out.append({"line": name, "v_kms": int(v), "E_keV": e, "norm_best": a_best, "dW_best": Wb - w_best,
                        "norm90_abs": a_abs, "norm90_em": a_em, "EW_best_eV": ew(a_best),
                        "EW90_abs_eV": ew(a_abs), "EW90_em_eV": ew(a_em), "cont_density": dmean})
    for name in FE:
        r = [x for x in out if x["line"] == name]
        r0 = [x for x in r if x["v_kms"] == 0][0]
        worst = min(r, key=lambda x: x["EW90_abs_eV"])
        print(f"{name:13s} at rest: best EW {r0['EW_best_eV']:+6.1f} eV (dW {r0['dW_best']:.2f}); 90%: absorption EW > "
              f"{r0['EW90_abs_eV']:+6.1f} eV, emission EW < {r0['EW90_em_eV']:+6.1f} eV;  "
              f"weakest absorption limit over -5000..+1000 km/s: {worst['EW90_abs_eV']:+6.1f} eV at {worst['v_kms']:+d} km/s")
    (OUT / "limits.json").write_text(json.dumps(out, indent=1))


def significance():
    sims = []
    for f in sorted(OUT.glob("sims_seed*_n*.json")):
        sims += json.loads(f.read_text())
    n = len(sims)
    scan = json.loads((OUT / "scan.json").read_text())["rows"]
    tgt = json.loads((OUT / "targeted.json").read_text())

    def p_of(maxima, obs):
        k = int(np.sum(np.asarray(maxima) >= obs))
        p = (k + 1) / (n + 1)
        return p, float(gauss.isf(p)), k

    keys = [f"{sg}_{s}" for sg in SIGMAS for s in ("em", "abs")]
    whole = [max(s[k][0] for k in keys) for s in sims]
    res = {"n": n, "blind": {}, "targeted": {}}
    print(f"{n} simulations (continuum shape refitted per fake)")
    print("noise maximum dW (50/90/99%): " + "; ".join(
        f"{k} {np.percentile([s[k][0] for s in sims], 50):.1f}/{np.percentile([s[k][0] for s in sims], 90):.1f}/"
        f"{np.percentile([s[k][0] for s in sims], 99):.1f}" for k in keys)
        + f"; whole search {np.percentile(whole, 50):.1f}/{np.percentile(whole, 90):.1f}/{np.percentile(whole, 99):.1f}")
    for sg in SIGMAS:
        for sign in ("em", "abs"):
            rr = [r for r in scan if r["sigma_keV"] == sg and ((r["norm"] > 0) if sign == "em" else (r["norm"] < 0))]
            if not rr:
                continue
            b = max(rr, key=lambda r: r["dW"])
            k = f"{sg}_{sign}"
            pa = p_of([s[k][0] for s in sims], b["dW"])
            pw = p_of(whole, b["dW"])
            print(f"  sigma {sg} {sign:3s}: peak dW {b['dW']:5.2f} at {b['E_keV']:.2f} keV | p(same width, sign) "
                  f"{pa[0]:.4f} [{pa[1]:.1f}σ]  p(whole search) {pw[0]:.4f} [{pw[1]:.1f}σ]")
            res["blind"][k] = {"E_keV": b["E_keV"], "dW": b["dW"], "norm": b["norm"], "p_same": pa, "p_whole": pw}
    pt = p_of([s["targeted"] for s in sims], tgt["dW"])
    print(f"  targeted Fe XXV+XXVI absorption: dW {tgt['dW']:.2f}  p = {pt[0]:.3f} [{pt[1]:.1f}σ]")
    print(f"  baseline nuisance refit gains in fakes: median {np.median([s['base_shift'] for s in sims]):.1f} "
          f"(expected ~ number of nuisance parameters, {10 + (len(INST_E) if INST else 0)})")
    res["targeted"] = {"dW": tgt["dW"], "best": tgt["best"], "p": pt}
    (OUT / "significance.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
