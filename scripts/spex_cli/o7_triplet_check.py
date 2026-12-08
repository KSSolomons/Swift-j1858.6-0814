#!/usr/bin/env python
"""Did the O VII triplet change between 2019 and 2020? The intercombination line with the velocity free.

The 2019-vs-2020 comparison (rgs_2019_check.py lines) put the O VII i line at Buisson et al.'s O VII velocity
(+450 km/s) and found 2020 i = -9.5 [-17.2, +5.1] vs 2019 +29.4 [+20.6, +39.4] (1e-6 ph cm^-2 s^-1), z = 3.7.
Two things make that number fragile:
  * coverage: only RGS1 sees O VII (RGS2 CCD 4 is dead), and in 2020 RGS1 has a dead column at 21.78-21.83 A,
    on top of O VII i (21.80 A at rest, 21.833 A at +450 km/s). In 2019 0831791201 has one at 21.79-21.82 A;
    0831791701 has none. The 2020 counts per unit i flux depend on velocity through that column (mode coverage).
  * velocity: the 2019 triplet velocity is only known to +100..+600 km/s (90%), and the 2020 i flux swings from
    positive to negative across that range, i.e. as the line moves off the dead column.
So this script tests the change with the velocity profiled rather than fixed (mode lrtest):
  joint data vector [2020 Persistent+Shallow RGS, 2019 0831791201+0831791701 RGS], frozen continua (the fast
  setups of rgs_shape_freedom/rgs_2019_check; shape freedom moves line fluxes by < 4 mA in 2020);
  r and f free in each year; H1: i free in each year, H0: one i flux for both years;
  velocity common to both years (same emitter) or separate; Delta C = C(H0) - C(H1), minimised over velocity
  (-1500..+1500 km/s, 50 km/s steps), FWHM 100 and 1000 km/s; p from chi2(1) (Wilks; one constraint).
It also prints the i flux in each year and the fixed-velocity z on a grid of velocities (mode vscan).
Output: products/2019_joint/rgs/spex/joint_O1201_O1701/fast/o7_triplet_check.json.
Not covered here (needs SPEX): RGS order 2 does not reach O VII (it stops at ~19 A), so it cannot help.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import chi2, norm

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fast_line_scan as F  # noqa: E402

C_KMS = F.C_KMS
O7 = {"r": 21.60, "i": 21.80, "f": 22.10}      # as rgs_2019_check.O7 / line_upper_limits.LINES
INST19 = [("rgs1", "O1201"), ("rgs2", "O1201"), ("rgs1", "O1701"), ("rgs2", "O1701")]
OUT = F.REPO / "products" / "2019_joint" / "rgs" / "spex" / "joint_O1201_O1701" / "fast" / "o7_triplet_check.json"
VG = list(range(-1500, 1501, 50))
DCHI = 2.706


def fit_multi(n, mu0, T, iters=80):
    """Minimise C over several amplitudes at once (Newton, least-squares step, kept inside mu > 0)."""
    a = np.zeros(T.shape[0])
    for _ in range(iters):
        mu = np.maximum(mu0 + a @ T, 1e-30)
        g = 2 * T @ (1 - n / mu)
        H = 2 * (T * (n / mu ** 2)) @ T.T
        step = -np.linalg.lstsq(H, g, rcond=None)[0]
        s = 1.0
        while np.any(mu0 + (a + s * step) @ T <= 0) and s > 1e-8:
            s *= 0.5
        a = a + s * step
        if np.max(np.abs(s * step)) < 1e-10 * (np.max(np.abs(a)) + 1e-12):
            break
    return a, F.cstat(n, mu0 + a @ T)


class Joint:
    def __init__(self):
        self.S = {2020: F.Setup(), 2019: F.Setup(obsid="2019_joint", joint="joint_O1201_O1701", inst=INST19)}
        self.n = np.r_[self.S[2020].n_bin, self.S[2019].n_bin]
        self.mu0 = np.r_[self.S[2020].mu_bin, self.S[2019].mu_bin]
        self.n20 = len(self.S[2020].n_bin)
        self._t = {}

    def t(self, year, k, v, w):
        key = (year, k, v, w)
        if key not in self._t:
            self._t[key] = self.S[year].templates([O7[k] * (1 + v / C_KMS)], w)[0]
        return self._t[key]

    def pad(self, year, t):
        z = np.zeros(len(self.n))
        if year == 2020:
            z[:self.n20] = t
        else:
            z[self.n20:] = t
        return z

    def fit(self, v20, v19, tied, w):
        """Rows: r20, f20, r19, f19, then i20, i19 (H1) or i (H0). Returns C and fluxes in 1e-6 ph/cm2/s."""
        rows = [self.pad(2020, self.t(2020, "r", v20, w)), self.pad(2020, self.t(2020, "f", v20, w)),
                self.pad(2019, self.t(2019, "r", v19, w)), self.pad(2019, self.t(2019, "f", v19, w))]
        i20, i19 = self.pad(2020, self.t(2020, "i", v20, w)), self.pad(2019, self.t(2019, "i", v19, w))
        rows += [i20 + i19] if tied else [i20, i19]
        a, c = fit_multi(self.n, self.mu0, np.vstack(rows))
        return float(c), (a * 1e2).tolist()          # amplitude in ph m^-2 s^-1 -> 1e-6 ph cm^-2 s^-1

    def year_fit(self, year, v, w, fix_i=None):
        """One year alone: r, i, f free (or i fixed at fix_i, 1e-6 units). Returns C, fluxes."""
        S = self.S[year]
        T = np.vstack([self.t(year, k, v, w) for k in ("r", "i", "f")])
        if fix_i is None:
            a, c = fit_multi(S.n_bin, S.mu_bin, T)
            return float(c), (a * 1e2).tolist()
        a, c = fit_multi(S.n_bin, S.mu_bin + fix_i * 1e-2 * T[1], T[[0, 2]])
        return float(c), [a[0] * 1e2, fix_i, a[1] * 1e2]


def coverage(J):
    print("counts in the fit per 1e-5 ph cm^-2 s^-1 (FWHM 100 km/s), per spectrum")
    out = {}
    for year in (2020, 2019):
        S = J.S[year]
        e = np.cumsum([0] + [p["nbin"] for p in S.parts])
        for k in ("r", "i", "f"):
            for v in (-600, -300, 0, 300, 450, 600, 900):
                t = J.t(year, k, v, 100) * 0.1
                pp = {p["name"]: float(t[a:b].sum()) for p, a, b in zip(S.parts, e[:-1], e[1:])}
                out[f"{year} {k} {v:+d}"] = pp
                print(f"  {year} O VII {k} v={v:+5d}: " + "  ".join(f"{nm}:{c:5.1f}" for nm, c in pp.items() if c > 0.05))
    return out


def interval(J, year, v, w):
    """90% profiled interval on i (r, f free) in one year."""
    from scipy.optimize import brentq
    cb, a = J.year_fit(year, v, w)
    f = lambda x: J.year_fit(year, v, w, fix_i=x)[0] - (cb + DCHI)  # noqa: E731
    step = max(abs(a[1]), 1.0)
    hi = a[1] + step
    while f(hi) < 0:
        step *= 2
        hi = a[1] + step
    lo, step = a[1] - max(abs(a[1]), 1.0), max(abs(a[1]), 1.0)
    while f(lo) < 0 and step < 1e3:
        step *= 2
        lo = a[1] - step
    return a[1], brentq(f, lo, a[1]), brentq(f, a[1], hi)


def vscan(J):
    print("\nO VII i (r, f free), FWHM 100, at fixed common velocity; z as rgs_2019_comparison")
    rows = []
    for v in (-900, -600, -300, 0, 150, 300, 450, 600, 900):
        f20, lo20, hi20 = interval(J, 2020, v, 100)
        f19, lo19, hi19 = interval(J, 2019, v, 100)
        s20 = ((hi20 if f19 > f20 else lo20) - f20) / 1.645
        s19 = ((f19 - lo19) if f19 > f20 else (hi19 - f19)) / 1.645
        z = (f19 - f20) / np.hypot(s19, s20)
        rows.append({"v": v, "i2020": [f20, lo20, hi20], "i2019": [f19, lo19, hi19], "z": float(z),
                     "lam_i_A": O7["i"] * (1 + v / C_KMS)})
        print(f"  v {v:+5d} (i at {O7['i'] * (1 + v / C_KMS):.3f} A): 2020 {f20:+6.1f} [{lo20:+6.1f}, {hi20:+6.1f}]"
              f"   2019 {f19:+6.1f} [{lo19:+6.1f}, {hi19:+6.1f}]   z {z:+.1f}")
    return rows


def lrtest(J):
    res = {}
    for w in (100, 1000):
        H1 = {v: J.fit(v, v, False, w) for v in VG}
        H0 = {v: J.fit(v, v, True, w) for v in VG}
        v1, v0 = min(H1, key=lambda v: H1[v][0]), min(H0, key=lambda v: H0[v][0])
        d = H0[v0][0] - H1[v1][0]
        p = float(chi2.sf(d, 1))
        cmin = H1[v1][0]
        v90 = [v for v in VG if H1[v][0] - cmin <= DCHI]
        sep1 = min((J.fit(a, b, False, w)[0], a, b) for a in VG[::2] for b in VG[::2])
        sep0 = min((J.fit(a, b, True, w)[0], a, b) for a in VG[::2] for b in VG[::2])
        d2 = sep0[0] - sep1[0]
        p2 = float(chi2.sf(d2, 1))
        c19 = {v: J.year_fit(2019, v, w)[0] for v in VG}
        m19 = min(c19.values())
        v19 = [v for v in VG if c19[v] - m19 <= DCHI]
        res[w] = {"common_v": {"H1_v": v1, "H1_fluxes_r20_f20_r19_f19_i20_i19": H1[v1][1], "H0_v": v0,
                               "H0_fluxes_r20_f20_r19_f19_i": H0[v0][1], "dC": d, "p": p,
                               "sigma_two_sided": float(norm.isf(p / 2)), "v90_H1": [min(v90), max(v90)],
                               "dC_tie_at_fixed_v": {v: H0[v][0] - H1[v][0] for v in VG}},
                  "separate_v": {"H1_v20_v19": sep1[1:], "H0_v20_v19": sep0[1:], "dC": d2, "p": p2,
                                 "sigma_two_sided": float(norm.isf(p2 / 2))},
                  "v90_2019_alone": [min(v19), max(v19)], "v_best_2019_alone": min(c19, key=c19.get)}
        r = res[w]
        print(f"\nFWHM {w} km/s")
        print(f"  2019 alone: triplet velocity {r['v_best_2019_alone']:+d}, 90% {min(v19):+d}..{max(v19):+d} km/s")
        print(f"  common v:   H1 v {v1:+d} (i2020 {H1[v1][1][4]:+.1f}, i2019 {H1[v1][1][5]:+.1f}); H0 v {v0:+d}"
              f" (i {H0[v0][1][4]:+.1f});  dC {d:.2f}, p {p:.4f} ({norm.isf(p / 2):.1f} sigma)")
        print(f"  separate v: H1 v2020 {sep1[1]:+d}, v2019 {sep1[2]:+d}; dC {d2:.2f}, p {p2:.4f} ({norm.isf(p2 / 2):.1f} sigma)")
        print("  dC(tie i) at fixed common v: " + ", ".join(f"{v:+d}: {H0[v][0] - H1[v][0]:.1f}"
                                                         for v in (-600, -300, 0, 150, 300, 450, 600, 900)))
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["coverage", "vscan", "lrtest", "all"], nargs="?", default="all")
    a = ap.parse_args()
    J = Joint()
    out = json.loads(OUT.read_text()) if OUT.exists() else {}
    if a.mode in ("coverage", "all"):
        out["coverage_counts_per_1e-5"] = coverage(J)
    if a.mode in ("vscan", "all"):
        out["i_vs_velocity"] = vscan(J)
    if a.mode in ("lrtest", "all"):
        out["lrtest"] = lrtest(J)
    OUT.write_text(json.dumps(out, indent=1, default=float))
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
