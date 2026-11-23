#!/usr/bin/env python
"""Self-tests of the fast scan + simulation machinery before trusting any global significance (plan §4 C4).

  2. local null distribution: at fixed wavelengths, noise-only Delta C must follow chi2(1)
     (P > 2.71, 3.84, 6.63 = 10, 5, 1 %), with emission and absorption about equally frequent;
  3. the fakes resemble the data: baseline C of the fakes vs SPEX expected C (1201.7 +- 49.7), real 1234.9;
  4. convergence: dC/da ~ 0 at the fitted amplitude for every trial line, no amplitude pinned at a bound;
  5. injection: a line of known strength at a known wavelength is recovered there with the expected Delta C.
(Check 1, fast scan = SPEX scan at all grid points, is `fast_line_scan.py validate`.)
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fast_line_scan as F  # noqa: E402


def main():
    nsim = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    rng = np.random.default_rng(12345)
    S = F.Setup()
    grid = np.round(np.arange(7.02, 27.99, 0.02), 4)
    T = S.templates(grid, 100)
    covered = T.sum(axis=1) > 0
    print(f"{covered.sum()} of {len(grid)} grid points have any response (others fall in masked gaps)")

    # --- checks 2-4 on noise-only fakes from the baseline ---
    dcs, signs, cbase, grads, pinned = [], [], [], [], 0
    for _ in range(nsim):
        n = rng.poisson(S.mu_bin).astype(float)
        cb = F.cstat(n, S.mu_bin)
        a, c = F.fit_norms(n, S.mu_bin, T)
        mu = np.maximum(S.mu_bin[None, :] + a[:, None] * T, 1e-30)
        g = 2 * np.sum(T * (1 - n[None, :] / mu), axis=1)
        h = 2 * np.sum(T * T * n[None, :] / mu ** 2, axis=1)
        grads.append(np.max(np.abs(g[covered]) / np.sqrt(h[covered])))   # gradient in units of 1 sigma of a
        with np.errstate(divide="ignore", invalid="ignore"):
            lo = np.where(T > 0, -S.mu_bin[None, :] / T, -np.inf).max(axis=1) * 0.999
        pinned += int(np.sum(np.isclose(a[covered], lo[covered], rtol=1e-6)))
        dcs.append((cb - c)[covered])
        signs.append(np.sign(a[covered]))
        cbase.append(cb)
    dcs, signs = np.array(dcs), np.array(signs)
    print("\n[2] local null distribution at fixed wavelengths (all covered grid points pooled):")
    for thr in (2.71, 3.84, 6.63, 9.0):
        print(f"    P(dC > {thr:4.2f}) = {np.mean(dcs > thr) * 100:6.3f} %   chi2(1) expects {chi2.sf(thr, 1) * 100:6.3f} %")
    print(f"    mean dC = {dcs.mean():.3f} (expect 1.0);  fraction emission = {np.mean(signs > 0):.3f} (expect ~0.5)")
    worst = np.argsort(-np.abs(dcs.mean(axis=0) - 1))[:3]
    print("    positions with the largest deviation of mean dC from 1:",
          ", ".join(f"{grid[covered][i]:.2f} A ({dcs.mean(axis=0)[i]:.2f})" for i in worst))
    print(f"\n[3] fakes' baseline C: mean {np.mean(cbase):.1f}, sd {np.std(cbase):.1f}  "
          f"(SPEX expected 1201.7 +- 49.7; real data 1234.9 -> {(1234.9 - np.mean(cbase)) / np.std(cbase):+.2f} sd)")
    print(f"\n[4] convergence: max |dC/da| / sqrt(d2C/da2) over all fits = {np.max(grads):.2e} (should be << 1); "
          f"amplitudes pinned at the positivity bound: {pinned}")

    # --- check 5: injection-recovery ---
    print("\n[5] injection-recovery (unresolved line, 200 fakes each):")
    for lam0, frac in [(18.97, -0.25), (21.60, 0.30), (12.13, -0.15), (15.01, 0.15)]:
        j = int(np.argmin(np.abs(grid - lam0)))
        t = T[j]
        # amplitude so the line's counts equal `frac` x the continuum counts in the bins it touches (signed)
        core = t > 0.2 * t.max()
        amp = frac * S.mu_bin[core].sum() / t[core].sum()
        mu_true = np.maximum(S.mu_bin + amp * t, 1e-9)
        # expected dC: Asimov estimate on the noise-free spectrum with the line
        a1, c1 = F.fit_norms(mu_true, S.mu_bin, t[None, :])
        dc_asimov = F.cstat(mu_true, S.mu_bin) - c1[0]
        got, where = [], []
        for _ in range(200):
            n = rng.poisson(mu_true).astype(float)
            a, c = F.fit_norms(n, S.mu_bin, T)
            dc = F.cstat(n, S.mu_bin) - c
            k = int(np.argmax(dc))
            got.append(dc[j])
            where.append(grid[k])
        where = np.array(where)
        print(f"    {lam0:6.2f} A, {'abs' if frac < 0 else 'em '} {abs(frac) * 100:3.0f}% of local continuum:"
              f" expected dC ~ {dc_asimov:5.1f};  dC at true position median {np.median(got):5.1f};"
              f" global peak within 0.04 A of truth in {np.mean(np.abs(where - lam0) <= 0.04) * 100:3.0f}% of fakes")


if __name__ == "__main__":
    main()
