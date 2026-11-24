#!/usr/bin/env python
"""Phase C, step 3: are the 2019 RGS emission lines (Buisson et al. 2020, MNRAS 498, 68) present in 2020?

Buisson et al. 2020, Table 1 (combined 2019 RGS data, ObsIDs 0831791201 + 0831791701; 90% credible intervals;
line strengths in 1e-6 ph cm^-2 s^-1; positive velocity = redshift, same as here; widths < 1600-4300 km/s):
    O VIII Lya   8 (-7, +10)   v = +400 (-2700, +2900) km/s
    O VII        13 (-8, +9)   v = +450 (-1250, +1700) km/s   (one O VII line; which triplet member is not stated
                                                               in the table, so all three and the summed triplet are tested)
    N VII Lya    9 (-4, +5)    v = +650 (-600, +680) km/s
Their continuum: blackbody kT ~ 0.44 keV, L ~ 2e38 erg/s (15 kpc); line strengths are photon fluxes.

Here, on the 2020 joint Persistent+Shallow RGS spectrum with the continuum shape free (rgs_shape_freedom.Model):
for each line at the 2019 velocity and at rest, FWHM 100 and 1000 km/s, the best photon flux, its 90% interval
(profiled Delta C = 2.706), and the profiled Delta C of the 2019 central flux relative to the best fit
(> 2.706: the 2019 value is excluded at 90%), and the two-epoch tension
z = (F2019 - F2020) / sqrt(s2019^2 + s2020^2), each s from the 90% half-interval on the side facing the other value
(/1.645; Gaussian approximation; the 2019 errors are Bayesian credible intervals). Fluxes are corrected for the absorbers in the model, as the 2019
line strengths are (their model absorbs lines and continuum alike). Same-flux comparison only: it assumes the line
emitter did not scale with the continuum between the two epochs.
Output: fast/shape/comparison_2019.json.
"""
from __future__ import annotations

import json

import numpy as np

import rgs_shape_freedom as R
import line_upper_limits as LUL

C_KMS = 299792.458
B2020 = {  # name: (flux 1e-6 ph/cm2/s, lo err, hi err, velocity km/s)
    "O VIII Lya": (8.0, 7.0, 10.0, 400.0),
    "O VII": (13.0, 8.0, 9.0, 450.0),
    "N VII Lya": (9.0, 4.0, 5.0, 650.0),
}
LAM = dict(LUL.LINES)


def templates(M, name, v, w):
    if name == "O VII":     # test each triplet member and the summed triplet (equal photon flux in r, i, f)
        ts = {f"O VII {k}": M.S.templates([LAM[f'O VII {k}'] * (1 + v / C_KMS)], w)[0] for k in ("r", "i", "f")}
        ts["O VII r+i+f (equal)"] = sum(ts.values()) / 3.0
        return ts
    return {name: M.S.templates([LAM[name] * (1 + v / C_KMS)], w)[0]}


def main():
    M = R.Model("split")
    pnull, tnull = R.null_fit(M)
    out = []
    print(f"{'line':22s} {'v':>5s} {'FWHM':>5s} | {'2020 flux (1e-6 ph/cm2/s), 90%':>32s} | {'2019':>12s} | "
          f"{'dC(2019 flux)':>13s} {'z(2019-2020)':>12s}")
    for name, (f19, lo19, hi19, v19) in B2020.items():
        for v in (v19, 0.0):
            for w in (100, 1000):
                for lab, t in templates(M, name, v, w).items():
                    if t.max() <= 0:
                        continue
                    a, alo, ahi, tb, bound = R.profile_interval(M, t, pnull)
                    _, t19 = M.fit(M.n, mu0=M.mu0 + f19 * 1e-6 * 1e4 * t, p0=pnull)   # amplitude in ph m^-2 s^-1
                    dc19 = float(t19[0]) - tb
                    f20 = a * 1e2
                    s20 = ((ahi if f19 > f20 else alo) * 1e2 - f20) / 1.645
                    s19 = (lo19 if f19 > f20 else hi19) / 1.645
                    z = (f19 - f20) / np.hypot(s19, s20)
                    rec = {"line": lab, "v_kms": v, "fwhm_kms": w, "flux_1e-6": a * 1e2, "lo90_1e-6": alo * 1e2,
                           "hi90_1e-6": ahi * 1e2, "lo_at_boundary": bound, "dC_line": tnull - tb,
                           "flux2019_1e-6": f19, "dC_at_2019_flux": dc19, "excluded90": dc19 > LUL.DCHI, "tension_z": float(z)}
                    out.append(rec)
                    print(f"{lab:22s} {v:+5.0f} {w:5d} | {a * 1e2:+7.1f}  [{alo * 1e2:+7.1f}, {ahi * 1e2:+7.1f}]"
                          f"{'*' if bound else ' '}        | {f19:4.0f} -{lo19:.0f}/+{hi19:.0f} | {dc19:7.2f}"
                          f"{'  excl.' if dc19 > LUL.DCHI else '       '} {z:+6.1f}")
    (R.SHAPE_DIR / "comparison_2019.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
