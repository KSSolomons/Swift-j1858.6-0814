#!/usr/bin/env python
"""Phase C (pn): Fe K line search on pn Persistent + Shallow, with W-stat and simulation-calibrated significance.

Setup (PyXspec): data group 1 = Persistent, 2 = Shallow (0.7-8 keV, ftgrouppha-opt grouping, background spectra
loaded, W-stat). Model TBabs(gal) * TBabs(loc) * (bbodyrad + powerlaw + gaussian). Continua frozen at the XSPEC
fits: Persistent = pn/xspec/Persistent/continuum.json; Shallow = same shape with its own loc N_H and overall scale
(pn/xspec/Shallow/absorber_freenorm M0). The Gaussian (energy, width, norm) is shared by the two groups (same photon
flux); its norm may be negative (absorption).

From XSPEC we export, per noticed grouped bin: source counts S, raw background counts B, the background-to-source
exposure x area factor, the baseline model counts, and line templates (folded counts per unit Gaussian norm). The scan
and simulations then run in numpy with W-stat (Cash 1979 / XSPEC manual: background profiled per bin), validated
against XSPEC's statistic and against XSPEC line fits.

Modes:  validate | scan | targeted | simulate N
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import norm as gauss

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "xspec_cli"))
import xspec  # noqa: E402

OBS = "0865600201"
PN = REPO / "products" / OBS / "pn"
OUT = PN / "xspec" / "fek_scan"
xspec.Xset.chatter = 0
xspec.Xset.logChatter = 0
xspec.Xset.abund = "lpgp"
xspec.Fit.statMethod = "cstat"   # with background spectra loaded XSPEC uses W-stat
xspec.Fit.query = "yes"
GAL_NH = 0.183
GRID = np.round(np.arange(5.50, 8.0001, 0.05), 3)
SIGMAS = (0.0, 0.1)              # keV: unresolved, broad
C_KMS = 299792.458
FE_LINES = {"Fe XXV He-a": 6.700, "Fe XXVI Ly-a": 6.966}


def setup():
    cont = json.loads((PN / "xspec" / "Persistent" / "continuum.json").read_text())
    sh = json.loads((PN / "xspec" / "Shallow" / "absorber_freenorm" / "summary.json").read_text())["M0"]
    xspec.AllData.clear()
    xspec.AllModels.clear()
    import os
    os.chdir(PN / "spec")
    xspec.AllData("1:1 pn_source_Persistent_grp.pha 2:2 pn_source_Shallow_grp.pha")
    for i, iv in ((1, "Persistent"), (2, "Shallow")):
        s = xspec.AllData(i)
        s.response = f"pn_rmf_{iv}.rmf"
        s.response.arf = f"pn_arf_{iv}.arf"
        s.background = f"pn_bkg_{iv}.fits"
        s.ignore("**-0.7 8.0-**")
    xspec.AllData.ignore("bad")
    m1 = xspec.Model("TBabs*TBabs*(bbodyrad+powerlaw+gaussian)")
    m2 = xspec.AllModels(2)
    v = {1: GAL_NH, 2: cont["loc_nh"]["value"], 3: cont["bb_kT"]["value"], 4: cont["bb_norm"]["value"],
         5: cont["pow_gamma"]["value"], 6: cont["pow_norm"]["value"], 7: 6.7, 8: 0.0, 9: 0.0}
    for i, x in v.items():
        m1(i).values = x
        m1(i).frozen = True
    m1(9).values = [0.0, 1e-6, -1.0, -1.0, 1.0, 1.0]       # allow negative norm
    m1(9).frozen = True
    scale = sh["pow_norm"]["value"] / cont["pow_norm"]["value"]
    for i, x in ((2, sh["loc_nh"]["value"]), (4, cont["bb_norm"]["value"] * scale), (6, sh["pow_norm"]["value"])):
        m2(i).untie()
        m2(i).values = x
        m2(i).frozen = True
    return m1, m2, scale


class Data:
    """Per-bin arrays for both groups, from XSPEC."""

    def __init__(self):
        self.m1, self.m2, self.scale = setup()
        self.groups = []
        for g in (1, 2):
            s = xspec.AllData(g)
            from astropy.io import fits
            hs = fits.open(s.fileName)[1].header
            hb = fits.open(s.background.fileName)[1].header
            ts, tb = s.exposure, s.background.exposure
            ratio = hs["BACKSCAL"] / hb["BACKSCAL"]             # source/background area
            S = np.array(s.values) * ts                          # total counts per bin
            Bscaled_rate = np.array(s.background.values)        # bkg rate scaled to source area
            B = Bscaled_rate * tb / ratio                        # raw background counts
            self.groups.append(dict(S=S, B=B, ts=ts, tbeff=tb / ratio,
                                    intS=float(np.max(np.abs(S - np.round(S)))), intB=float(np.max(np.abs(B - np.round(B))))))
        xspec.Plot.device = "/null"
        xspec.Plot.xAxis = "keV"
        self.energy = []
        for g in (1, 2):
            xspec.Plot("data", g) if False else None
        self.base = self.folded()

    def folded(self):
        return [np.array(xspec.AllModels(1).folded(1)) * self.groups[0]["ts"],
                np.array(xspec.AllModels(2).folded(2)) * self.groups[1]["ts"]]

    def template(self, e, sig, eps=1e-4):
        self.m1(7).values = e
        self.m1(8).values = sig
        self.m1(9).values = eps
        f = self.folded()
        self.m1(9).values = 0.0
        return np.concatenate([(f[k] - self.base[k]) / eps for k in (0, 1)])

    def arrays(self):
        S = np.concatenate([g["S"] for g in self.groups])
        B = np.concatenate([g["B"] for g in self.groups])
        ts = np.concatenate([np.full(len(g["S"]), g["ts"]) for g in self.groups])
        tb = np.concatenate([np.full(len(g["S"]), g["tbeff"]) for g in self.groups])
        mu = np.concatenate(self.base)
        return S, B, ts, tb, mu


def wstat(S, B, ts, tb, mcounts):
    """XSPEC W-stat (background profiled per bin). mcounts = model SOURCE counts = ts * model rate."""
    m = np.maximum(mcounts / ts, 1e-300)        # model rate
    t = ts + tb
    W = np.zeros(np.broadcast_shapes(np.shape(S), np.shape(m)))
    S = np.broadcast_to(S, W.shape)
    B = np.broadcast_to(B, W.shape)
    m = np.broadcast_to(m, W.shape)
    ts_ = np.broadcast_to(ts, W.shape)
    tb_ = np.broadcast_to(tb, W.shape)
    t_ = np.broadcast_to(t, W.shape)
    # general case
    d = np.sqrt((t_ * m - S - B) ** 2 + 4 * t_ * B * m)
    f = (S + B - t_ * m + d) / (2 * t_)
    with np.errstate(divide="ignore", invalid="ignore"):
        lS = np.where(S > 0, S * (np.log(np.maximum(ts_ * m + ts_ * f, 1e-300)) - np.log(np.maximum(S, 1e-300)) - 1 + 1), 0)
        gen = ts_ * m + t_ * f - np.where(S > 0, S * np.log(np.maximum(ts_ * m + ts_ * f, 1e-300)), 0) \
            - np.where(B > 0, B * np.log(np.maximum(tb_ * f, 1e-300)), 0) \
            - np.where(S > 0, S * (1 - np.log(np.maximum(S, 1e-300))), 0) - np.where(B > 0, B * (1 - np.log(np.maximum(B, 1e-300))), 0)
    del lS
    # S == 0: W = ts m - B ln(tb/t)
    s0 = ts_ * m - B * np.log(tb_ / t_)
    # B == 0 (and S > 0): if m < S/t: W = -ts m - S ln(ts/t) ... XSPEC manual special case
    with np.errstate(divide="ignore", invalid="ignore"):
        b0_small = -tb_ * m - S * np.log(ts_ / t_)
        b0_large = ts_ * m + S * (np.log(np.maximum(S, 1e-300)) - np.log(np.maximum(ts_ * m, 1e-300)) - 1)
    b0 = np.where(m < S / t_, b0_small, b0_large)
    W = np.where(S == 0, s0, np.where(B == 0, b0, gen))
    return 2 * W.sum(axis=-1)


def fit_amp(S, B, ts, tb, mu, T, lo=-1.0, iters=60):
    """Minimise W over one amplitude per template row (golden/Newton hybrid via numeric derivatives)."""
    a = np.zeros(T.shape[0])
    with np.errstate(divide="ignore", invalid="ignore"):
        amin = np.where(T > 0, -mu[None, :] / T, -np.inf).max(axis=1) * 0.999
        amax = np.where(T < 0, -mu[None, :] / T, np.inf).min(axis=1) * 0.999
    scale = np.maximum(np.sqrt(np.abs(mu).sum()) / np.maximum(np.abs(T).sum(axis=1), 1e-300), 1e-12)
    for _ in range(iters):
        h = 1e-3 * scale
        w0 = wstat(S, B, ts, tb, mu[None, :] + a[:, None] * T)
        wp = wstat(S, B, ts, tb, mu[None, :] + (a + h)[:, None] * T)
        wm = wstat(S, B, ts, tb, mu[None, :] + (a - h)[:, None] * T)
        g = (wp - wm) / (2 * h)
        c = (wp - 2 * w0 + wm) / h ** 2
        step = np.where(c > 0, -g / c, -np.sign(g) * scale)
        a_new = np.clip(a + step, amin, amax)
        if np.all(np.abs(a_new - a) <= 1e-7 * scale):
            a = a_new
            break
        a = a_new
    return a, wstat(S, B, ts, tb, mu[None, :] + a[:, None] * T)


def bank(D, sigmas=SIGMAS, grid=GRID):
    T, lab = [], []
    for sg in sigmas:
        for e in grid:
            T.append(D.template(float(e), sg))
            lab.append((float(e), sg))
    return np.array(T), lab


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "validate"
    OUT.mkdir(parents=True, exist_ok=True)
    D = Data()
    S, B, ts, tb, mu = D.arrays()
    print(f"counts integrality: {[ (g['intS'], g['intB']) for g in D.groups ]};  Shallow scale {D.scale:.4f}")
    W0 = wstat(S, B, ts, tb, mu)
    xspec.Fit.show() if False else None
    print(f"baseline W: numpy {W0:.3f}   XSPEC {xspec.Fit.statistic:.3f}   bins {len(S)}")
    if mode == "validate":
        for e, sg in ((6.70, 0.0), (6.97, 0.0), (6.40, 0.1)):
            T = D.template(e, sg)[None, :]
            a, w = fit_amp(S, B, ts, tb, mu, T)
            # XSPEC fit of the same line (norm only)
            D.m1(7).values, D.m1(8).values, D.m1(9).values = e, sg, 0.0
            D.m1(9).frozen = False
            xspec.Fit.perform()
            wx, ax = xspec.Fit.statistic, D.m1(9).values[0]
            D.m1(9).values = 0.0
            D.m1(9).frozen = True
            print(f"  line {e:.2f} keV sigma {sg}: numpy norm {a[0]:+.3e} dW {W0 - w[0]:.3f} | XSPEC norm {ax:+.3e} dW {W0 - wx:.3f}")
        return
    T, lab = bank(D)
    if mode == "scan":
        a, w = fit_amp(S, B, ts, tb, mu, T)
        dW = W0 - w
        rows = [{"E_keV": e, "sigma_keV": sg, "dW": float(d), "norm": float(x)} for (e, sg), d, x in zip(lab, dW, a)]
        (OUT / "scan.json").write_text(json.dumps(rows, indent=1))
        for sg in SIGMAS:
            r = [x for x in rows if x["sigma_keV"] == sg]
            for sign, pick in (("em", lambda x: x["norm"] > 0), ("abs", lambda x: x["norm"] < 0)):
                rr = [x for x in r if pick(x)]
                if rr:
                    b = max(rr, key=lambda x: x["dW"])
                    print(f"  sigma {sg:.1f} keV {sign:3s}: max dW {b['dW']:.2f} at {b['E_keV']:.2f} keV (norm {b['norm']:+.2e})")
        return
    if mode in ("targeted", "simulate"):
        # targeted: Fe XXV + Fe XXVI absorption, common velocity -5000..+1000 km/s (outflows blue-shift), two free
        # (negative) norms; statistic = dW of the 2-line fit, maximised over velocity
        vels = np.arange(-5000, 1001, 250)
        pairs = [(D.template(6.700 * (1 - v / C_KMS) ** -1 * 1.0 if False else 6.700 / (1 + v / C_KMS), 0.0),
                  D.template(6.966 / (1 + v / C_KMS), 0.0)) for v in vels]

        def pair_fit(S_, B_, mu_):
            best = (0.0, None)
            for v, (t1, t2) in zip(vels, pairs):
                a = np.zeros(2)
                # coordinate descent on the two amplitudes (lines barely overlap at pn resolution)
                for _ in range(6):
                    m_other = mu_ + a[1] * t2
                    a0, _w = fit_amp(S_, B_, ts, tb, m_other, t1[None, :])
                    a[0] = a0[0]
                    m_other = mu_ + a[0] * t1
                    a1, w = fit_amp(S_, B_, ts, tb, m_other, t2[None, :])
                    a[1] = a1[0]
                if a[0] < 0 or a[1] < 0:          # at least one absorption line
                    d = wstat(S_, B_, ts, tb, mu_) - w[0]
                    if d > best[0]:
                        best = (float(d), (int(v), float(a[0]), float(a[1])))
            return best
        obs = pair_fit(S, B, mu)
        print(f"targeted Fe XXV+XXVI absorption: max dW {obs[0]:.2f} at v, norm25, norm26 = {obs[1]}")
        if mode == "targeted":
            (OUT / "targeted.json").write_text(json.dumps({"dW": obs[0], "best": obs[1]}, indent=1))
            return
        nsim = int(sys.argv[2]) if len(sys.argv) > 2 else 500
        seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
        rng = np.random.default_rng(seed)
        # truth: source model + background rate estimated from the data (profile f at the baseline)
        m = mu / ts
        t = ts + tb
        d = np.sqrt((t * m - S - B) ** 2 + 4 * t * B * m)
        fb = (S + B - t * m + d) / (2 * t)          # background rate per source area
        sims = []
        for k in range(nsim):
            Ss = rng.poisson(mu + ts * fb).astype(float)
            Bs = rng.poisson(tb * fb).astype(float)
            # refit each group's continuum scale (as the real continuum level was fitted)
            mu_fit = mu.copy()
            n1 = len(D.groups[0]["S"])
            for sl_ in (slice(0, n1), slice(n1, None)):
                tsc = mu[sl_][None, :]
                aa, _ = fit_amp(Ss[sl_], Bs[sl_], ts[sl_], tb[sl_], mu[sl_], tsc)
                mu_fit[sl_] = mu[sl_] * (1 + aa[0])
            Wb = wstat(Ss, Bs, ts, tb, mu_fit)
            a, w = fit_amp(Ss, Bs, ts, tb, mu_fit, T)
            dW = Wb - w
            rec = {}
            for sg in SIGMAS:
                msk = np.array([lb[1] == sg for lb in lab])
                for sign, mm in (("em", a > 0), ("abs", a < 0)):
                    sel = msk & mm
                    rec[f"{sg}_{sign}"] = float(dW[sel].max()) if sel.any() else 0.0
            rec["targeted"] = pair_fit(Ss, Bs, mu_fit)[0]
            sims.append(rec)
            if (k + 1) % 50 == 0:
                print(f"   {k + 1} sims", flush=True)
        (OUT / f"sims_seed{seed}_n{nsim}.json").write_text(json.dumps(sims))


if __name__ == "__main__":
    main()
