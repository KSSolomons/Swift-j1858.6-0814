#!/usr/bin/env python
"""Phase C (pn): Fe K search in the DIPS (Dipping_HighFlux + Dipping_LowFlux), for the NICER comparison.

Asai et al. (2024) found Fe XXVI absorption (EW 17 +- 5 eV) in NICER data from 2020 March, which may include dips;
pn_fek_freecont.py (version 2) tested only Persistent + Shallow (|EW| < 26 eV, 90%). This is the same search on
the dip intervals, with the v2 machinery (numpy W-stat, linearised continuum refitted in every fit and every fake,
instrumental-line nuisance terms, `--bkg own|eclipse|pooled`, `--noinst`), imported from pn_fek_freecont.py.
Differences from v2:
  * band 2-10 keV (default; `--emin`): the dip spectra need two absorbers below 2 keV (B5), but above 2 keV one
    neutral partial coverer describes the dip curvature, and Fe K needs only a correct local continuum;
  * model per interval TBabs(gal, fixed) * TBpcf(N_H, f = 1) * (bbodyrad + powerlaw + line + nuisance lines),
    with N_H, kT, bb norm, Gamma, pow norm free per interval (10 parameters). Above 2 keV the covering fraction
    runs to its limit (0.99997 HighFlux, 0.993 LowFlux, free fit): partial covering matters only for the leaked
    soft flux below 2 keV. Left free, f sits on its hard limit, its derivative template is wrong (the +step is
    refused) and the N_H-f degeneracy sends the linearised continuum to unphysical values, so f is fixed at 1
    (a single fully covering local absorber per interval); `--pcf` frees it again for comparison; the line and the nuisance lines
    sit inside the absorber (an absorption line in the dips is then relative to the absorbed continuum, as observed);
  * HighFlux and LowFlux have different absorbers; the line has one photon flux for both (as in v2).
EW: relative to the exposure-weighted absorbed continuum at the line energy (the continuum the line is seen on).
Modes:  validate | scan | targeted | limits | simulate N SEED | significance
Output: products/0865600201/pn/xspec/fek_dips/<inst|noinst>_<bkg>/.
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

EMIN = 2.0
if "--emin" in sys.argv:
    _i = sys.argv.index("--emin")
    EMIN = float(sys.argv[_i + 1])
    del sys.argv[_i:_i + 2]
FREE_PCF = "--pcf" in sys.argv
if FREE_PCF:
    sys.argv.remove("--pcf")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pn_fek_freecont as V2  # noqa: E402  (parses --bkg / --noinst from sys.argv)
import xspec  # noqa: E402
from pn_fek_scan import wstat  # noqa: E402

INTERVALS = ("Dipping_HighFlux", "Dipping_LowFlux")
BAND = (EMIN, 10.0)
INST, INST_E, BKG, BKG_FILE = V2.INST, V2.INST_E, V2.BKG, V2.BKG_FILE
OUT = V2.PN / "xspec" / "fek_dips" / (f"{'inst' if INST else 'noinst'}_{BKG}" + ("" if EMIN == 2.0 else f"_e{EMIN:g}") + ("_pcf" if FREE_PCF else ""))
GRID = V2.GRID
SIGMAS, VELS, FE, C_KMS, DCHI = V2.SIGMAS, V2.VELS, V2.FE, V2.C_KMS, V2.DCHI
# TBabs(1 nH) TBpcf(2 nH, 3 pcf, 4 z) bbodyrad(5 kT, 6 norm) powerlaw(7 Gamma, 8 norm) gaussian(9 E, 10 sig, 11 norm)
# nuisance gaussians from 12
CONT_PARS = (2, 3, 5, 6, 7, 8) if FREE_PCF else (2, 5, 6, 7, 8)
PNAMES = {2: "loc_nh", 3: "pcf", 5: "bb_kT", 6: "bb_norm", 7: "pow_gamma", 8: "pow_norm"}
LE, LS, LN, NU0 = 9, 10, 11, 12
NP = len(CONT_PARS)
START = {"Dipping_HighFlux": (1.70, 0.61), "Dipping_LowFlux": (8.8, 0.72)}   # B5 XSPEC (N_H 1e22, f)


def setup():
    cont = json.loads((V2.PN / "xspec" / "Persistent" / "continuum.json").read_text())
    xspec.AllData.clear()
    xspec.AllModels.clear()
    os.chdir(V2.PN / "spec")
    xspec.AllData(" ".join(f"{i}:{i} pn_source_{iv}_grp.pha" for i, iv in enumerate(INTERVALS, start=1)))
    for i, iv in enumerate(INTERVALS, start=1):
        s = xspec.AllData(i)
        s.response = f"pn_rmf_{iv}.rmf"
        s.response.arf = f"pn_arf_{iv}.arf"
        s.background = BKG_FILE.format(iv=iv)
        s.ignore(f"**-{BAND[0]} {BAND[1]}-**")
    xspec.AllData.ignore("bad")
    m1 = xspec.Model("TBabs*TBpcf*(bbodyrad+powerlaw+gaussian" + "+gaussian" * (len(INST_E) if INST else 0) + ")")
    ms = [xspec.AllModels(i) for i in range(1, len(INTERVALS) + 1)]
    if INST:
        for k, e in enumerate(INST_E):
            m1(NU0 + 3 * k).values = e
            m1(NU0 + 3 * k).frozen = True
            m1(NU0 + 1 + 3 * k).values = 0.0
            m1(NU0 + 1 + 3 * k).frozen = True
            m1(NU0 + 2 + 3 * k).values = [0.0, 1e-6, -1.0, -1.0, 1.0, 1.0]
            m1(NU0 + 2 + 3 * k).frozen = False
    v = {1: V2.GAL_NH, 4: 0.0, 5: cont["bb_kT"]["value"], 6: cont["bb_norm"]["value"],
         7: cont["pow_gamma"]["value"], 8: cont["pow_norm"]["value"], LE: 6.7, LS: 0.0}
    for i, x in v.items():
        m1(i).values = x
        m1(i).frozen = i not in CONT_PARS
    m1(LN).values = [0.0, 1e-6, -1.0, -1.0, 1.0, 1.0]
    m1(LN).frozen = True
    for m, iv in zip(ms, INTERVALS):
        for i in CONT_PARS:
            if m is not m1:
                m(i).untie()
            m(i).frozen = False
        m(2).values = [START[iv][0], 0.01, 0.0, 0.0, 100.0, 100.0]
        m(3).values = [START[iv][1] if FREE_PCF else 1.0, 0.01, 0.0, 0.0, 1.0, 1.0]
        m(3).frozen = not FREE_PCF
    xspec.Fit.nIterations = 1000
    best = None
    for start in range(4):
        if start:
            for m in ms:
                m(7).values = m(7).values[0] + (0.05, -0.05, 0.1)[start - 1]
                m(5).values = m(5).values[0] * (1.05, 0.95, 1.0)[start - 1]
                if FREE_PCF:
                    m(3).values = min(0.95, max(0.2, m(3).values[0] + (0.05, -0.05, 0.1)[start - 1]))
        try:
            xspec.Fit.perform()
            xspec.Fit.perform()
        except Exception as exc:                       # noqa: BLE001
            print("  fit restart failed:", exc)
            continue
        w = xspec.Fit.statistic
        if best is None or w < best[0] - 1e-6:
            best = (w, [[m(i).values[0] for i in CONT_PARS] for m in ms])
    for m, vals in zip(ms, best[1]):
        for i, x in zip(CONT_PARS, vals):
            m(i).values = x
    xspec.Fit.perform()
    for k in range(len(INST_E) if INST else 0):
        m1(NU0 + 2 + 3 * k).frozen = True
    return m1, ms


class Data:
    def __init__(self):
        from astropy.io import fits
        self.m1, self.ms = setup()
        self.W_xspec = xspec.Fit.statistic
        self.groups = []
        for g in range(1, len(INTERVALS) + 1):
            s = xspec.AllData(g)
            hs = fits.open(s.fileName)[1].header
            hb = fits.open(s.background.fileName)[1].header
            ts, tb = s.exposure, s.background.exposure
            ratio = hs["BACKSCAL"] / hb["BACKSCAL"]
            self.groups.append(dict(S=np.array(s.values) * ts, B=np.array(s.background.values) * tb / ratio,
                                    ts=ts, tbeff=tb / ratio, n=len(s.values)))
        self.cont = [{PNAMES[i]: m(i).values[0] for i in CONT_PARS} for m in self.ms]
        for m in self.ms:
            for i in CONT_PARS:
                m(i).frozen = True
        self.base = self.folded()
        self.C = self.cont_templates()

    def folded(self):
        return np.concatenate([np.array(xspec.AllModels(g).folded(g)) * self.groups[g - 1]["ts"]
                               for g in range(1, len(INTERVALS) + 1)])

    def cont_templates(self):
        rows, self.cont_step = [], []
        for m in self.ms:
            for i in CONT_PARS:
                x0 = m(i).values[0]
                h = 0.01 if i in (3, 7) else 0.01 * abs(x0)
                m(i).values = x0 + 0.5 * h
                up = self.folded()
                m(i).values = x0 - 0.5 * h
                dn = self.folded()
                m(i).values = x0
                rows.append(up - dn)
                self.cont_step.append(h)
        return np.array(rows)

    def template(self, e, sig, eps=1e-4):
        self.m1(LE).values = e
        self.m1(LS).values = sig
        self.m1(LN).values = eps
        f = self.folded()
        self.m1(LN).values = 0.0
        return (f - self.base) / eps

    def nuis_template(self, k, eps=1e-4):
        par = self.m1(NU0 + 2 + 3 * k)
        x0 = par.values[0]
        par.values = x0 + eps
        f = self.folded()
        par.values = x0
        return (f - self.base) / eps

    def arrays(self):
        S = np.concatenate([g["S"] for g in self.groups])
        B = np.concatenate([g["B"] for g in self.groups])
        ts = np.concatenate([np.full(g["n"], g["ts"]) for g in self.groups])
        tb = np.concatenate([np.full(g["n"], g["tbeff"]) for g in self.groups])
        return S, B, ts, tb, self.base.copy()


class Fitter(V2.Fitter):
    def __init__(self, D: Data):
        self.D = D
        self.S, self.B, self.ts, self.tb, self.mu0 = D.arrays()
        self.n_cont = len(D.C)
        self.C = np.vstack([D.C] + [D.nuis_template(k)[None, :] for k in range(len(INST_E))]) if INST else D.C
        p, _ = self.baseline()
        self.p_base = p
        self.mu0 = self.mu0 + p @ self.C
        self.cont = [{PNAMES[i]: c[PNAMES[i]] + p[NP * j + k] * D.cont_step[NP * j + k]
                      for k, i in enumerate(CONT_PARS)} for j, c in enumerate(D.cont)]


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "validate"
    OUT.mkdir(parents=True, exist_ok=True)
    if mode == "significance":
        return significance()
    D = Data()
    F = Fitter(D)
    W0 = wstat(F.S, F.B, F.ts, F.tb, D.base)
    pb, Wb = F.baseline()
    print(f"band {BAND[0]}-{BAND[1]} keV, bkg {BKG}, nuisance lines {INST}; bins {len(F.S)}; baseline W: numpy {W0:.3f}"
          f"  XSPEC {D.W_xspec:.3f}  numpy after nuisance refit {Wb:.3f}  (XSPEC dof {xspec.Fit.dof})")
    for name, c in zip(INTERVALS, F.cont):
        print(f"   {name:17s} " + "  ".join(f"{k} {v:.4g}" for k, v in c.items()))
    if mode == "validate":
        res = []
        for e, sg in ((6.70, 0.0), (6.97, 0.0), (6.40, 0.1), (6.80, 0.0)):
            L = D.template(e, sg)[None, None, :]
            p, w = F.fit_lines(L)
            nuis0 = [D.m1(NU0 + 2 + 3 * k).values[0] for k in range(len(INST_E) if INST else 0)]
            for m in D.ms:
                for i in CONT_PARS:
                    m(i).frozen = False
            for k in range(len(nuis0)):
                D.m1(NU0 + 2 + 3 * k).frozen = False
            D.m1(LE).values, D.m1(LS).values = e, sg
            D.m1(LN).values = [float(p[0, 0]), 1e-6, -1.0, -1.0, 1.0, 1.0]
            D.m1(LN).frozen = False
            xspec.Fit.perform()
            wx, ax = xspec.Fit.statistic, D.m1(LN).values[0]
            D.m1(LN).values = 0.0
            D.m1(LN).frozen = True
            for k, x in enumerate(nuis0):
                D.m1(NU0 + 2 + 3 * k).values = [x, 1e-6, -1.0, -1.0, 1.0, 1.0]
                D.m1(NU0 + 2 + 3 * k).frozen = True
            for m, c in zip(D.ms, D.cont):
                for i in CONT_PARS:
                    m(i).values = c[PNAMES[i]]
                    m(i).frozen = True
            print(f"  line {e:.2f} keV sigma {sg}: numpy norm {p[0, 0]:+.3e} dW {Wb - w[0]:6.3f} | "
                  f"XSPEC (non-linear, all free) norm {ax:+.3e} dW {D.W_xspec - wx:6.3f}")
            res.append({"E": e, "sigma": sg, "np_norm": float(p[0, 0]), "np_dW": float(Wb - w[0]),
                        "xs_norm": ax, "xs_dW": D.W_xspec - wx})
        (OUT / "validate.json").write_text(json.dumps({"W_numpy": W0, "W_xspec": D.W_xspec, "dof": xspec.Fit.dof,
                                                       "lines": res, "continuum": D.cont}, indent=1))
        return
    if mode == "scan":
        L, lab = V2.blind_bank(D)
        p, w = F.fit_lines(L)
        dW = Wb - w
        rows = [{"E_keV": e, "sigma_keV": sg, "dW": float(d), "norm": float(x)} for (e, sg), d, x in zip(lab, dW, p[:, 0])]
        (OUT / "scan.json").write_text(json.dumps({"baseline_W": Wb, "continuum": F.cont, "rows": rows}, indent=1))
        for k, v in V2.summarise_blind(p[:, 0], dW, lab).items():
            print(f"  {k:8s}: max dW {v[0]:.2f} at {v[1]} keV (norm {v[2]:+.2e})")
        return
    if mode == "targeted":
        p, w = F.fit_lines(V2.targeted_bank(D))
        obs = V2.targeted_stat(p, Wb - w)
        print(f"targeted Fe XXV + Fe XXVI absorption: max dW {obs[0]:.2f} at (v, norm25, norm26) = {obs[1]}")
        (OUT / "targeted.json").write_text(json.dumps({"dW": obs[0], "best": obs[1]}, indent=1))
        return
    if mode == "limits":
        return limits(D, F, Wb)
    if mode == "simulate":
        nsim = int(sys.argv[2]) if len(sys.argv) > 2 else 500
        seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
        rng = np.random.default_rng(2000 + seed)
        Lb, lab = V2.blind_bank(D)
        Lt = V2.targeted_bank(D)
        m = F.mu0 / F.ts
        t = F.ts + F.tb
        d = np.sqrt((t * m - F.S - F.B) ** 2 + 4 * t * F.B * m)
        fb = (F.S + F.B - t * m + d) / (2 * t)
        sims, t0 = [], time.time()
        for k in range(nsim):
            Ss = rng.poisson(F.mu0 + F.ts * fb).astype(float)
            Bs = rng.poisson(F.tb * fb).astype(float)
            _, wbase = F.baseline(Ss, Bs)
            pb_, wb_ = F.fit_lines(Lb, Ss, Bs)
            rec = V2.summarise_blind(pb_[:, 0], wbase - wb_, lab)
            pt_, wt_ = F.fit_lines(Lt, Ss, Bs)
            rec["targeted"] = V2.targeted_stat(pt_, wbase - wt_)[0]
            rec["base_shift"] = float(wstat(Ss, Bs, F.ts, F.tb, F.mu0) - wbase)
            sims.append(rec)
            if (k + 1) % 25 == 0:
                print(f"   {k + 1} sims  ({(time.time() - t0) / (k + 1):.2f} s each)", flush=True)
                (OUT / f"sims_seed{seed}_n{nsim}.json").write_text(json.dumps(sims))
        (OUT / f"sims_seed{seed}_n{nsim}.json").write_text(json.dumps(sims))
        return
    raise SystemExit(f"unknown mode {mode}")


def limits(D, F, Wb):
    """90% limits on Fe XXV / XXVI (unresolved), continuum + absorbers + nuisance lines profiled. EW relative to the
    exposure-weighted ABSORBED continuum at the line energy, from the XSPEC model (line norm 0)."""
    out = []
    expo = np.array([g["ts"] for g in D.groups])
    xspec.AllModels.setEnergies("1.0 12.0 11000 lin")
    # absorbed continuum: the XSPEC best fit (D.cont). Not F.cont: where a component is negligible (the LowFlux
    # power law in some fits) the linear refit moves its parameters far along a flat direction (negative norm,
    # Gamma < 0) without changing the counts, and XSPEC refuses such values, leaving a mixed, wrong continuum.
    eng = np.linspace(1.0, 12.0, 11001)
    flux = [np.array(D.ms[g].values(g + 1)) / np.diff(eng) for g in range(len(INTERVALS))]   # ph/cm2/s/keV
    for m, c in zip(D.ms, D.cont):
        for i in CONT_PARS:
            m(i).values = c[PNAMES[i]]
    xspec.AllModels.setEnergies("reset")
    ec = 0.5 * (eng[1:] + eng[:-1])
    for name, e0 in FE.items():
        for v in VELS:
            e = e0 / (1 + v / C_KMS)
            t = D.template(e, 0.0)
            p, w = F.fit_lines(t[None, None, :])
            a_best, w_best = float(p[0, 0]), float(w[0])

            def prof(a):
                _, wa = V2.newton(F.S, F.B, F.ts, F.tb, F.mu0 + a * t, F.C)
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
            de = np.array([np.interp(e, ec, f) for f in flux])
            dmean = float(np.sum(de * expo) / expo.sum())
            ew = lambda a: a / dmean * 1e3                      # noqa: E731  eV
            out.append({"line": name, "v_kms": int(v), "E_keV": e, "norm_best": a_best, "dW_best": Wb - w_best,
                        "norm90_abs": a_abs, "norm90_em": a_em, "EW_best_eV": ew(a_best),
                        "EW90_abs_eV": ew(a_abs), "EW90_em_eV": ew(a_em), "cont_density_absorbed": dmean})
    for name in FE:
        r = [x for x in out if x["line"] == name]
        r0 = [x for x in r if x["v_kms"] == 0][0]
        worst = min(r, key=lambda x: x["EW90_abs_eV"])
        print(f"{name:13s} at rest: best EW {r0['EW_best_eV']:+6.1f} eV (dW {r0['dW_best']:.2f}); 90%: "
              f"{r0['EW90_abs_eV']:+6.1f} < EW < {r0['EW90_em_eV']:+6.1f} eV;  weakest absorption limit over "
              f"-5000..+1000 km/s: {worst['EW90_abs_eV']:+6.1f} eV at {worst['v_kms']:+d} km/s")
    (OUT / "limits.json").write_text(json.dumps(out, indent=1))


def significance():
    V2.OUT = OUT
    V2.INST_E = INST_E if INST else ()
    return V2.significance()


if __name__ == "__main__":
    main()
