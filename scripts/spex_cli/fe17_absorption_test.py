#!/usr/bin/env python
"""Targeted test: is there Fe XVII ABSORPTION (one ion, one velocity) in the joint Persistent+Shallow RGS spectrum?

Motivation: at rest wavelength, 15.01 A (dC 3.4) and 17.05 A (dC 4.7) both lean to absorption, and RGS2-Persistent
showed a deficit at 16.76 A (Fe XVII 16.78). In absorption the line ratios are fixed by oscillator strengths, so a
real absorber must show them together with physical ratios:
    line (A)   f (approx.)        3C 15.014  2.31 | 3D 15.261  0.59 | 3F 16.776  0.10 | 3G 17.051  0.12
  optically thin:  EW_l ∝ f_l lam_l^2          (17.05 is ~15x weaker than 15.01)
  saturated:       EW_l ∝ lam_l                (flat part of the curve of growth; ratios ~ wavelength)
One free strength (EW of 3C, negative = absorption) with the other lines tied by the ratio of the chosen regime.
Trials: velocity -1000..+1000 km/s (100 km/s steps) x FWHM 100 / 1000 km/s x {thin, saturated}; the statistic is the
maximum absorption Delta C over all of them, and its global p comes from noise-only simulations with exactly the same
trials. Also reported: Delta C when the four lines are fitted independently at rest (sum), for comparison.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fast_line_scan as F  # noqa: E402

FE17 = [(15.014, 2.31), (15.261, 0.59), (16.776, 0.10), (17.051, 0.12)]
VELS = np.arange(-1000, 1001, 100)
WIDTHS = (100, 1000)


def unit_templates(S, lam, v):
    """Binned template for an EW of 1 A at `lam`, i.e. scaled by continuum density / line counts per unit flux."""
    t = S.templates([lam], v)[0]
    cont, line = 0.0, 0.0
    inst = np.concatenate([np.full(p["nbin"], k) for k, p in enumerate(S.parts)])
    core = t > 0.2 * t.max() if t.max() > 0 else np.zeros_like(t, bool)
    for k, p in enumerate(S.parts):
        if not np.any(core & (inst == k)):
            continue
        near = np.abs(p["chan_lam"] - lam) < 0.1
        cont += p["mu"][near].sum() / p["chan_w"][near].sum()
        e0 = F.HC / lam
        sig = max(e0 * v / F.C_KMS / 2.3548, 1e-9)
        frac = F.ndtr((p["eg2"] - e0) / sig) - F.ndtr((p["eg1"] - e0) / sig)
        tr = np.interp(0.5 * (p["eg1"] + p["eg2"]), S.t_e, S.t_val)
        line += np.sum(frac * tr * p["area_g"]) * p["exp"] * p["insnorm"]
    return t * (cont / line) if line > 0 else t * 0.0     # amplitude 1 <=> EW 1 A


def composite_bank(S):
    """All trial templates (n_trials x n_bins): amplitude = EW of the 3C line in A (negative = absorption)."""
    bank, labels = [], []
    for v in WIDTHS:
        for dv in VELS:
            shift = 1 + dv / F.C_KMS
            units = [unit_templates(S, lam * shift, v) for lam, _ in FE17]
            for regime in ("thin", "saturated"):
                if regime == "thin":
                    w = np.array([f * lam ** 2 for lam, f in FE17])
                else:
                    w = np.array([lam for lam, _ in FE17])
                w = w / w[0]                                   # EW of each line relative to 3C
                bank.append(sum(wi * u for wi, u in zip(w, units)))
                labels.append((v, int(dv), regime))
    return np.array(bank), labels


def main():
    nsim = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    S = F.Setup()
    J = F.REPO / "products" / "0865600201" / "rgs" / "spex" / "joint_Persistent_Shallow"
    bank, labels = composite_bank(S)
    n, mu0 = S.n_bin, S.mu_bin
    c0 = F.cstat(n, mu0)
    a, c = F.fit_norms(n, mu0, bank)
    dc = c0 - c
    absn = a < 0
    print("Real data, Fe XVII absorber (EW of 3C, mA; dC):")
    for regime in ("thin", "saturated"):
        for v in WIDTHS:
            m = np.array([(lb[0] == v and lb[2] == regime) for lb in labels]) & absn
            if not m.any():
                print(f"   {regime:9s} {v:5d} km/s: no absorption solution at any velocity")
                continue
            i = np.where(m)[0][np.argmax(dc[m])]
            r0 = [j for j, lb in enumerate(labels) if lb == (v, 0, regime)][0]
            print(f"   {regime:9s} {v:5d} km/s: best at {labels[i][1]:+5d} km/s, EW(3C) {a[i] * 1e3:+6.1f} mA, dC {dc[i]:5.2f}"
                  f"   | at rest: EW(3C) {a[r0] * 1e3:+6.1f} mA, dC {dc[r0]:5.2f} ({'abs' if a[r0] < 0 else 'em'})")
    # independent fits at rest, for comparison
    ind = []
    for lam, _ in FE17:
        for v in (100,):
            t = unit_templates(S, lam, v)
            ai, ci = F.fit_norms(n, mu0, t[None, :])
            ind.append((lam, ai[0] * 1e3, c0 - ci[0]))
    print("Independent fits at rest (unresolved): " + ", ".join(f"{l:.2f} A EW {e:+.0f} mA dC {d:.2f}" for l, e, d in ind)
          + f"  | sum dC {sum(d for *_, d in ind):.2f} for 4 parameters")
    obs = float(np.max(np.where(absn, dc, 0.0)))
    iobs = int(np.argmax(np.where(absn, dc, 0.0)))
    print(f"\nTest statistic (max absorption dC over {len(labels)} trials): {obs:.2f} at {labels[iobs]}")

    # simulations with the same trials
    rng = np.random.default_rng(2026)
    edges = np.cumsum([0] + [p["nbin"] for p in S.parts])
    sl = [slice(x, y) for x, y in zip(edges[:-1], edges[1:])]
    src = S.mu_bin - S.bkg_bin
    mx = np.empty(nsim)
    for k in range(nsim):
        truth = S.bkg_bin.copy()
        lvl = rng.normal(1.0, 0.027)
        for j, s_ in enumerate(sl):
            truth[s_] += src[s_] * lvl * (1.0 if j == 0 else rng.normal(1.0, 0.02))
        nn = rng.poisson(truth).astype(float)
        mu_fit = S.bkg_bin.copy()
        for s_ in sl:
            sc = 1.0
            for _ in range(30):
                mu = np.maximum(sc * src[s_] + S.bkg_bin[s_], 1e-30)
                step = -np.sum(src[s_] * (1 - nn[s_] / mu)) / np.sum(src[s_] ** 2 * nn[s_] / mu ** 2)
                sc += step
                if abs(step) < 1e-10:
                    break
            mu_fit[s_] += sc * src[s_]
        aa, cc = F.fit_norms(nn, mu_fit, bank)
        d = F.cstat(nn, mu_fit) - cc
        mx[k] = np.max(np.where(aa < 0, d, 0.0))
        if (k + 1) % 500 == 0:
            print(f"   {k + 1} simulations", flush=True)
    kk = int(np.sum(mx >= obs))
    p = (kk + 1) / (nsim + 1)
    print(f"\nNoise-only max absorption dC over the same trials: median {np.median(mx):.2f}, 90% {np.percentile(mx, 90):.2f},"
          f" 99% {np.percentile(mx, 99):.2f}")
    print(f"Global p (targeted Fe XVII absorption) = {p:.3f} ({kk}/{nsim}) -> {norm.isf(p):.1f} sigma")
    (J / "fast" / "fe17_absorption_test.json").write_text(json.dumps(
        {"obs_dC": obs, "obs_trial": labels[iobs], "obs_EW3C_mA": float(a[iobs] * 1e3), "p_global": p, "n_sims": nsim,
         "independent_rest": ind, "null_max_percentiles_50_90_99": list(np.percentile(mx, [50, 90, 99]))}, indent=1))


if __name__ == "__main__":
    main()
