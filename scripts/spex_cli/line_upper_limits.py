#!/usr/bin/env python
"""Phase C5: equivalent-width limits on the plan §1 lines from the joint Persistent+Shallow RGS spectrum.

At each line's rest wavelength and width (unresolved = 100 km/s, and 1000 km/s), on the REAL data, with the joint
baseline frozen (fast_line_scan.Setup; identical to SPEX within the validation): fit the line amplitude A, then find
where C = C_min + 2.706 on the emission (A > 0) and absorption (A < 0) side. Delta C = 2.706 is the usual X-ray
"90%" limit (two-sided 90% / one-sided 95% for one parameter, as XSPEC `error`). An absorption line cannot remove
more than the continuum, so its limit stops at the model >= 0 boundary (reported as "boundary").

Units:
  * A is the line photon flux at the source side of the absorbers (templates include the absorber transmission),
    in ph m^-2 s^-1 (SPEX responses are in m^2); reported in ph cm^-2 s^-1.
  * EW = line counts / continuum counts per A in the bins holding the line core (same instruments), in mA.
    Positive = emission, negative = absorption.
Coverage: which RGS see the line (O VII is in the RGS2 dead-CCD gap, Ne X in RGS1's).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fast_line_scan as F  # noqa: E402

LINES = [("N VII Lya", 24.78), ("O VII r", 21.60), ("O VII i", 21.80), ("O VII f", 22.10), ("O VIII Lya", 18.97),
         ("Fe XVII 17.05", 17.05), ("Fe XVII 15.01", 15.01), ("Ne IX r", 13.45), ("Ne X Lya", 12.13),
         ("Mg XI r", 9.17), ("Mg XII Lya", 8.42)]
DCHI = 2.706


def ew_factor(S, lam, v, t, inst_of_bin):
    """EW (mA) per unit line amplitude for the template t (one row of S.templates) at lam, width v.

    EW = line flux / continuum flux density, made mask-independent:
     - continuum counts per A from the per-channel source model in USED channels within +-0.1 A,
     - line counts per unit amplitude from the UNMASKED response (all channels),
     summed over the instruments that see the line core (both scale with area x exposure x norm).
    Returns (instruments covering the line, mA per unit amplitude, continuum counts per A)."""
    core = t > 0.2 * t.max()
    cov = sorted({S.parts[k]["name"].split()[0].upper() for k in np.unique(inst_of_bin[core])})
    cont_per_A, line_counts_per_A = 0.0, 0.0
    for k, p in enumerate(S.parts):
        if not np.any(core & (inst_of_bin == k)):
            continue
        near = np.abs(p["chan_lam"] - lam) < 0.1
        cont_per_A += p["mu"][near].sum() / p["chan_w"][near].sum()
        e0 = F.HC / lam
        sig = max(e0 * v / F.C_KMS / 2.3548, 1e-9)
        frac = F.ndtr((p["eg2"] - e0) / sig) - F.ndtr((p["eg1"] - e0) / sig)
        tr = np.interp(0.5 * (p["eg1"] + p["eg2"]), S.t_e, S.t_val)
        line_counts_per_A += np.sum(frac * tr * p["area_g"]) * p["exp"] * p["insnorm"]
    return cov, line_counts_per_A / cont_per_A * 1e3, cont_per_A


def main():
    S = F.Setup()
    J = F.REPO / "products" / "0865600201" / "rgs" / "spex" / "joint_Persistent_Shallow"
    binned = F.read_adum(J / "baseline" / "rgs_data.qdp")
    width_A = np.concatenate([2 * b[:, 1] for b in binned[:4]])
    inst_of_bin = np.concatenate([np.full(p["nbin"], k) for k, p in enumerate(S.parts)])
    src = S.mu_bin - S.bkg_bin
    n, mu0 = S.n_bin, S.mu_bin
    c0 = F.cstat(n, mu0)
    out = []
    print(f"{'line':15s} {'lam':>6s} {'FWHM':>5s} {'RGS':>9s} | {'best EW (mA)':>13s} {'dC':>5s} | "
          f"{'90% emission EW <':>18s} {'90% absorption EW >':>20s} | {'flux 90% (em), ph/cm2/s':>24s}")
    for name, lam in LINES:
        for v in (100, 1000):
            t = S.templates([lam], v)[0]
            if t.max() <= 0:
                continue
            cov, mA_per_amp, cont_per_A = ew_factor(S, lam, v, t, inst_of_bin)
            ew = lambda a: a * mA_per_amp  # noqa: E731  (mA)
            a_best, c_best = F.fit_norms(n, mu0, t[None, :])
            a_best, c_best = float(a_best[0]), float(c_best[0])
            cfun = lambda a: F.cstat(n, mu0 + a * t) - (c_best + DCHI)  # noqa: E731
            # upper end of the 90% interval (emission side): root of cfun above the best fit
            step = max(abs(a_best), 1e-4)
            hi = a_best + step
            while cfun(hi) < 0:
                step *= 2
                hi = a_best + step
            a_em = brentq(cfun, a_best, hi)
            # absorption side, bounded by mu >= 0
            with np.errstate(divide="ignore"):
                a_min = np.max(np.where(t > 0, -mu0 / t, -np.inf)) * 0.999999
            lo_end = a_min
            if cfun(lo_end) < 0:
                a_abs, bound = lo_end, True
            else:
                a_abs, bound = brentq(cfun, lo_end, a_best), False
            rec = {"line": name, "lambda_A": lam, "fwhm_kms": v, "covered_by": "+".join(cov),
                   "best_ew_mA": ew(a_best), "dC_best": c0 - c_best,
                   "ew90_emission_mA": ew(a_em), "ew90_absorption_mA": ew(a_abs), "absorption_at_boundary": bound,
                   "flux90_emission_ph_cm2_s": a_em * 1e-4, "best_flux_ph_cm2_s": a_best * 1e-4,
                   "continuum_counts_per_A": float(cont_per_A)}
            out.append(rec)
            print(f"{name:15s} {lam:6.2f} {v:5d} {'+'.join(cov):>9s} | {ew(a_best):+13.1f} {c0 - c_best:5.2f} | "
                  f"{ew(a_em):18.1f} {ew(a_abs):+20.1f}{' (boundary)' if bound else ''} | {a_em * 1e-4:24.2e}")
    (J / "fast" / "line_upper_limits.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
