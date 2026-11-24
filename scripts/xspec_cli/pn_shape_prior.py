#!/usr/bin/env python
"""pn constraint on the continuum SHAPE, as a Gaussian prior for the RGS fits (Phase C, RGS shape freedom).

Uses the pn Fe K v2 likelihood (pn_fek_freecont.py: Persistent + Shallow, 0.7-10 keV, W-stat, own background,
instrumental-line nuisance terms, linearised around the XSPEC best fit). The Hessian of W over all 16 parameters
(10 continuum + 6 nuisance) at the best fit gives the covariance (cov = 2 H^-1, W = -2 ln L + const). It is then
mapped to the shape parameters the RGS model uses, per interval:
    bb kT, pow Gamma, ln(bb norm / pow norm)
with N_H(loc), the overall level and the nuisance lines marginalised (RGS fits its own N_H and level).

Writes products/<obs>/rgs/spex/joint_Persistent_Shallow/fast/shape/pn_prior.json:
    mean  : XSPEC best-fit values (6: Persistent kT, Gamma, lnr; Shallow kT, Gamma, lnr)
    cov   : 6x6 covariance (Persistent-Shallow cross terms through the shared nuisance lines)
The RGS model is SPEX-based (hot absorber, Lodders abundances, different bb normalisation), so only the
covariance and the Shallow - Persistent DIFFERENCES are used there; the Persistent centre is the SPEX pn fit.

Run in the henv conda env (HEASoft + PyXspec).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pn_fek_freecont as P  # noqa: E402  (own background, nuisance lines on: the v2 default)


def main():
    D = P.Data()
    F = P.Fitter(D)
    S, B, ts, tb, mu = F.S, F.B, F.ts, F.tb, F.mu0          # mu0 = the full baseline fit (expansion point)
    h = 1e-4 * np.maximum(mu, 1e-2)
    wp = P.wbins(S, B, ts, tb, mu + h)                       # per-bin 2W, shape (n,)
    wm = P.wbins(S, B, ts, tb, np.maximum(mu - h, 1e-12))
    w0 = P.wbins(S, B, ts, tb, mu)
    d1 = (wp - wm) / (2 * h)
    d2 = (wp - 2 * w0 + wm) / h ** 2
    C = F.C                                                  # (16, n) dmu per template unit
    g = C @ d1
    H = (C * d2) @ C.T
    cov_p = 2 * np.linalg.inv(H)
    print(f"baseline W {w0.sum():.3f} (XSPEC {D.W_xspec:.3f}); |grad| max {np.max(np.abs(g)):.2e} (should be ~0)")
    # template k changes parameter theta_k by p_k * step_k (CONT_PARS order: nh, kT, bb norm, Gamma, pow norm)
    step = np.array(D.cont_step)
    names = ["kT", "Gamma", "lnr"]
    mean, A = [], np.zeros((6, C.shape[0]))
    for j, c in enumerate(F.cont):
        o = 5 * j
        mean += [c["bb_kT"], c["pow_gamma"], np.log(c["bb_norm"] / c["pow_norm"])]
        A[3 * j + 0, o + 1] = step[o + 1]
        A[3 * j + 1, o + 3] = step[o + 3]
        A[3 * j + 2, o + 2] = step[o + 2] / c["bb_norm"]
        A[3 * j + 2, o + 4] = -step[o + 4] / c["pow_norm"]
    cov = A @ cov_p @ A.T
    err = np.sqrt(np.diag(cov))
    labels = [f"{iv} {n}" for iv in ("Persistent", "Shallow") for n in names]
    for l, m, e in zip(labels, mean, err):
        print(f"  {l:18s} {m:9.4f} +- {e:.4f}")
    corr = cov / np.outer(err, err)
    print("correlation:\n", np.array2string(corr, precision=2, suppress_small=True))
    out = P.REPO / "products" / P.OBS / "rgs" / "spex" / "joint_Persistent_Shallow" / "fast" / "shape"
    out.mkdir(parents=True, exist_ok=True)
    (out / "pn_prior.json").write_text(json.dumps({
        "source": "pn_fek_freecont v2 (own bkg, nuisance lines), Hessian of W at the linearised best fit",
        "labels": labels, "mean": mean, "cov": cov.tolist(), "err": err.tolist(),
        "W": float(w0.sum()), "W_xspec": D.W_xspec}, indent=1))
    print("wrote", out / "pn_prior.json")


if __name__ == "__main__":
    main()
