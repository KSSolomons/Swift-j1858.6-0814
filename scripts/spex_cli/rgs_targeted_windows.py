#!/usr/bin/env python
"""Phase C, RGS: targeted velocity windows at the plan section-1 lines, with the continuum shape free.

Uses the free-shape joint Persistent+Shallow model of rgs_shape_freedom.py (12 nuisance parameters refitted in
every fit, pn shape prior). Two tests, each calibrated with its own noise-only simulations (same bootstrap as the
blind scan: truth = null fit, Poisson RGS counts, pn prior centre redrawn):

(a) per-line windows: each section-1 RGS line (rest wavelengths as line_upper_limits.LINES) shifted by
    v = -3000 ... +3000 km/s (100 km/s steps; negative = blue-shift / outflow), FWHM 100 and 1000 km/s, one
    free amplitude of either sign. Statistic per line and sign: max Delta C over the window (both widths).
    p_window: same line and sign; p_set: maximum over all lines and both signs (the targeted search as a whole).
(b) joint 2019 set: N VII Lya, O VII r/i/f, O VIII Lya (the lines Buisson et al. 2020 saw in emission in 2019)
    at ONE common velocity, each with its own free amplitude (either sign). Statistic: max over v of Delta C
    (5 extra parameters), FWHM 100 and 1000 km/s. Also reported at v = 0.

Modes:  data | simulate [--nsim N --seed S] | significance
Outputs: products/<obs>/rgs/spex/joint_Persistent_Shallow/fast/shape/targeted/. Run in the spex conda env.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import norm

import rgs_shape_freedom as R
import line_upper_limits as LUL

OUT = R.SHAPE_DIR / "targeted"
VELS = np.arange(-3000, 3001, 100)
WID = (100, 1000)
SET2019 = ("N VII Lya", "O VII r", "O VII i", "O VII f", "O VIII Lya")
C_KMS = 299792.458


def bank(M):
    """Per-line window templates {(line, width): (nv, nbin)} and the joint-set templates {width: (nv, 5, nbin)}."""
    lines = dict(LUL.LINES)
    win = {}
    for name, lam in LUL.LINES:
        for w in WID:
            win[(name, w)] = M.S.templates(lam * (1 + VELS / C_KMS), w)
    joint = {w: np.stack([win[(nm, w)] for nm in SET2019], axis=1) for w in WID}
    return win, joint, lines


def run_tests(M, n, pnull, tnull, pmean, win, joint):
    """Delta C curves for every window and the joint set (both profiled over the nuisance parameters)."""
    res = {"window": {}, "joint": {}}
    for (name, w), T in win.items():
        keep = T.max(axis=1) > 0                       # positions with any coverage
        dc = np.zeros(len(VELS))
        a = np.zeros(len(VELS))
        if keep.any():
            P, t = M.fit(n, L=T[keep], pmean=pmean, p0=pnull)
            dc[keep], a[keep] = tnull - t, P[:, 0]
        res["window"][(name, w)] = (dc, a)
    for w, T in joint.items():
        P, t = M.fit(n, L=T, pmean=pmean, p0=pnull)
        res["joint"][w] = (tnull - t, P[:, :len(SET2019)])
    return res


def summarise(res):
    """Per-simulation record: max Delta C per line and sign (both widths), and the joint maxima."""
    rec = {}
    for name, _ in LUL.LINES:
        for sg in ("em", "abs"):
            best = 0.0
            for w in WID:
                dc, a = res["window"][(name, w)]
                m = a > 0 if sg == "em" else a < 0
                if m.any():
                    best = max(best, float(dc[m].max()))
            rec[f"{name}|{sg}"] = best
    for w in WID:
        dc, _ = res["joint"][w]
        rec[f"joint|{w}|max"] = float(dc.max())
        rec[f"joint|{w}|v0"] = float(dc[np.argmin(np.abs(VELS))])
    rec["joint|max"] = max(rec[f"joint|{w}|max"] for w in WID)
    return rec


def mode_data(M):
    OUT.mkdir(parents=True, exist_ok=True)
    win, joint, lines = bank(M)
    pnull, tnull = R.null_fit(M)
    res = run_tests(M, M.n, pnull, tnull, None, win, joint)
    out = {"lines": [], "joint": [], "summary": summarise(res)}
    print(f"{'line':15s} {'lam0':>6s} | {'emission: dC  v(km/s) FWHM  EW(mA)':>36s} | {'absorption: dC  v  FWHM  EW':>36s}")
    rows = []
    for name, lam in LUL.LINES:
        best = {}
        for w in WID:
            dc, a = res["window"][(name, w)]
            rows.append(np.c_[np.full(len(VELS), w), VELS, dc, a])
            for sg, m in (("em", a > 0), ("abs", a < 0)):
                if not m.any():
                    continue
                i = np.argmax(np.where(m, dc, -np.inf))
                if sg not in best or dc[i] > best[sg]["dC"]:
                    lam_v = lam * (1 + VELS[i] / C_KMS)
                    t = M.S.templates([lam_v], w)[0]
                    _, mA, _ = LUL.ew_factor(M.S, lam_v, w, t, M.inst_of_bin)
                    best[sg] = {"dC": float(dc[i]), "v_kms": int(VELS[i]), "fwhm_kms": w, "ew_mA": float(a[i] * mA)}
        np.savetxt(OUT / f"window_{name.replace(' ', '_')}.csv", np.vstack(rows[-len(WID):]), delimiter=",",
                   header="fwhm_kms,v_kms,dC,amp", comments="")
        out["lines"].append({"line": name, "lambda_A": lam, **{sg: best.get(sg) for sg in ("em", "abs")}})
        f = lambda b: f"{b['dC']:5.2f} {b['v_kms']:+6d} {b['fwhm_kms']:5d} {b['ew_mA']:+7.1f}" if b else "-"  # noqa: E731
        print(f"{name:15s} {lam:6.2f} | {f(best.get('em')):>36s} | {f(best.get('abs')):>36s}")
    for w in WID:
        dc, A = res["joint"][w]
        i = int(np.argmax(dc))
        ews = []
        for k, nm in enumerate(SET2019):
            lam_v = lines[nm] * (1 + VELS[i] / C_KMS)
            t = M.S.templates([lam_v], w)[0]
            _, mA, _ = LUL.ew_factor(M.S, lam_v, w, t, M.inst_of_bin)
            ews.append(float(A[i, k] * mA))
        out["joint"].append({"fwhm_kms": w, "v_best_kms": int(VELS[i]), "dC_max": float(dc[i]),
                             "dC_v0": float(dc[np.argmin(np.abs(VELS))]), "ew_mA_at_best": dict(zip(SET2019, ews))})
        np.savetxt(OUT / f"joint2019_{w}kms.csv", np.c_[VELS, dc, A], delimiter=",",
                   header="v_kms,dC," + ",".join(f"amp_{s.replace(' ', '_')}" for s in SET2019), comments="")
        print(f"joint 2019 set, FWHM {w}: max dC {dc[i]:.2f} at v = {VELS[i]:+d} km/s (dC at v=0: "
              f"{dc[np.argmin(np.abs(VELS))]:.2f}); EW (mA) {', '.join(f'{s} {e:+.0f}' for s, e in zip(SET2019, ews))}")
    (OUT / "data.json").write_text(json.dumps(out, indent=1))


def mode_simulate(M, nsim, seed, save_dir=None):
    dest = Path(save_dir) if save_dir else OUT     # e.g. on the home disk: the USB data drive can drop out
    dest.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(10_000 + seed)       # different streams from the blind-scan simulations
    win, joint, _ = bank(M)
    pnull, _ = R.null_fit(M)
    truth = M.mu0 + pnull @ M.Jm
    Lp = np.linalg.cholesky(M.pcov)
    out = []
    for i in range(nsim):
        n = rng.poisson(truth).astype(float)
        pm = pnull[M.pidx] + Lp @ rng.standard_normal(len(M.pidx))
        p_, t_ = R.null_fit(M, n, pm)
        out.append(summarise(run_tests(M, n, p_, t_, pm, win, joint)))
        if (i + 1) % 25 == 0:
            print(f"  seed {seed}: {i + 1} simulations", flush=True)
            (dest / f"sims_seed{seed}_n{nsim}.json").write_text(json.dumps(out))
    (dest / f"sims_seed{seed}_n{nsim}.json").write_text(json.dumps(out))


def pval(sim, obs):
    sim = np.asarray(sim)
    k = int(np.sum(sim >= obs))
    p = (k + 1) / (len(sim) + 1)
    return {"p": p, "err": float(np.sqrt(max(k, 1)) / len(sim)), "z": float(norm.isf(p)), "k": k, "n": len(sim)}


def mode_significance():
    sims = []
    for f in sorted(OUT.glob("sims_seed*_n*.json")):
        sims += json.loads(f.read_text())
    d = json.loads((OUT / "data.json").read_text())
    obs = d["summary"]
    keys = [k for k in obs if not k.startswith("joint")]
    set_max = [max(s[k] for k in keys) for s in sims]
    print(f"{len(sims)} noise-only simulations\n")
    print(f"targeted set maximum (all lines, both signs) in noise: 50/90/99% "
          f"{np.percentile(set_max, 50):.1f} / {np.percentile(set_max, 90):.1f} / {np.percentile(set_max, 99):.1f}")
    res = {"n_sims": len(sims), "windows": [], "joint": {}}
    print(f"\n{'line|sign':22s} {'obs dC':>7s} {'noise 50/90/99%':>17s} {'p_window':>9s} {'z':>5s} {'p_set':>7s} {'z':>5s}")
    for k in keys:
        s = [x[k] for x in sims]
        pw, ps = pval(s, obs[k]), pval(set_max, obs[k])
        res["windows"].append({"key": k, "dC": obs[k], "p_window": pw, "p_set": ps})
        print(f"{k:22s} {obs[k]:7.2f} {np.percentile(s, 50):5.1f}/{np.percentile(s, 90):4.1f}/{np.percentile(s, 99):4.1f} "
              f"{pw['p']:9.3f} {pw['z']:5.1f} {ps['p']:7.3f} {ps['z']:5.1f}")
    print()
    for k in [k for k in obs if k.startswith("joint")]:
        s = [x[k] for x in sims]
        p = pval(s, obs[k])
        res["joint"][k] = {"dC": obs[k], **p}
        print(f"{k:18s} obs dC {obs[k]:6.2f}  noise 50/90/99% {np.percentile(s, 50):.1f}/{np.percentile(s, 90):.1f}/"
              f"{np.percentile(s, 99):.1f}  p {p['p']:.3f} ({p['z']:.1f} sigma)")
    (OUT / "significance.json").write_text(json.dumps(res, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["data", "simulate", "significance"])
    ap.add_argument("--nsim", type=int, default=200)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--save-dir", default=None, help="simulate: write the sims here instead (copy them to the output dir after)")
    args = ap.parse_args()
    if args.mode == "significance":
        mode_significance()
        return
    M = R.Model("split")
    {"data": lambda: mode_data(M), "simulate": lambda: mode_simulate(M, args.nsim, args.seed, args.save_dir)}[args.mode]()


if __name__ == "__main__":
    main()
