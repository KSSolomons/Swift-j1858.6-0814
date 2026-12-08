#!/usr/bin/env python
"""Phase D2: fit pion emission grids (pion_emission_grid.py) to the RGS data with the continuum frozen.

For every grid point (log xi, N_H, n_H) and bulk velocity v (-1500 ... +1500 km/s), the pion emission spectrum
(omeg = 1) is shifted by v, folded through each RGS response with the fast setup (fast_line_scan.Setup.fold, same
absorber and instrument norms as the line scans) and its normalisation (omeg >= 0) fitted by C-stat against the
frozen-continuum baseline. Output: Delta C map, best point, omeg, and the predicted line fluxes at the best point.

--lines-only: fit only the narrow part of each pion spectrum (the spectrum minus its running median over
LINES_ONLY_A = 0.6 A; narrow recombination continua stay in). Reason (2026-12-07): on 2020, the full pion spectrum
gave Delta C 21.7 (log xi 0.5, N_H 1e23, omeg 0.83, velocity barely constrained), but its smooth part alone gave
24.6 and its lines alone 5.5 (6.3 at best over the grid, below the line-scan noise maximum ~10): the smooth
recombination / free-free emission absorbs small mismatches of the FROZEN continuum. The line content is what
the line detections constrain.

Modes:
  fit <grid.npz> <setup> <out.json> [--lines-only]   setup: 2019_o1 | 2019_o12 | 2020_o1 | 2020_o12 |
                                                     2020P_o12 | 2020S_o12 | 2020D_abs | 2020D_unabs
  lion <sed.json>                         ionising luminosity 1-1000 Ry (13.6 eV - 13.6 keV) of an SED, with cutoffs
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fast_line_scan as F  # noqa: E402
import rgs_2019_check as R19  # noqa: E402
import rgs_joint_fit as RJ  # noqa: E402

C_KMS = F.C_KMS
VGRID = np.arange(-1500, 1501, 100)
LINES_ONLY_A = 0.6
LINES = {"N VII Lya": 24.78, "O VII r": 21.60, "O VII i": 21.80, "O VII f": 22.10, "O VIII Lya": 18.97,
         "Ne IX r": 13.447, "Ne IX i": 13.553, "Ne IX f": 13.699, "Fe XIX 13.52": 13.525, "Ne X Lya": 12.134,
         "Fe XVII 15.01": 15.01, "Fe XVII 17.05": 17.05, "Mg XI r": 9.169, "Mg XII Lya": 8.421}


def setup(name):
    iv = ["Persistent", "Shallow"]
    if name == "2019_o1":
        return F.Setup(obsid="2019_joint", joint="joint_O1201_O1701", inst=R19.INST_O1)
    if name == "2019_o12":
        return F.Setup(obsid="2019_joint", joint="joint_O1201_O1701_o12",
                       inst=R19.INST_O1 + [(r + "o2", t) for r, t in R19.INST_O1])
    if name == "2020_o1":
        return F.Setup(joint="joint_Persistent_Shallow", inst=RJ.instruments(iv, "1"))
    if name == "2020_o12":
        return F.Setup(joint="joint_Persistent_Shallow_o12", inst=RJ.instruments(iv, "12"))
    # single 2020 phases (Phase C interval baselines). Dipping: order 1 only; the line behind the dip absorber
    # (compact emitter, "abs") or seen through the Persistent/Shallow absorber only (extended emitter, "unabs")
    if name in ("2020P_o12", "2020S_o12"):
        # the fast setup matches dump blocks by position, so build the joint one and keep one phase's spectra
        S = F.Setup(joint="joint_Persistent_Shallow_o12", inst=RJ.instruments(iv, "12"))
        want = "Persistent" if name[4] == "P" else "Shallow"
        edges = np.cumsum([0] + [q["nbin"] for q in S.parts])
        keep = [k for k, q in enumerate(S.parts) if q["name"].endswith(want)]
        sel = np.concatenate([np.arange(edges[k], edges[k + 1]) for k in keep])
        S.parts = [S.parts[k] for k in keep]
        S.n_bin, S.mu_bin, S.bkg_bin = S.n_bin[sel], S.mu_bin[sel], S.bkg_bin[sel]
        return S
    if name in ("2020D_abs", "2020D_unabs"):
        S = F.Setup(joint="joint_Dipping", inst=[("rgs1", "Dipping"), ("rgs2", "Dipping")])
        if name.endswith("unabs"):
            ps = F.Setup()
            S.t_e, S.t_val = ps.t_e, ps.t_val
        return S
    raise SystemExit(f"unknown setup {name}")


def line_fluxes(lam, flux, half=0.025):
    """Photon flux (1e-6 ph cm^-2 s^-1) within +-half A of each listed line, continuum-subtracted crudely by
    the median of the emission in a +-0.15 A window (RRC / continuum emission is small)."""
    out = {}
    dl = np.gradient(lam)
    for k, l0 in LINES.items():
        w = np.abs(lam - l0) < half
        side = (np.abs(lam - l0) < 0.15) & ~w
        base = np.median(flux[side]) if side.any() else 0.0
        out[k] = float(((flux[w] - base) * dl[w]).sum() * 1e2)       # ph/m2/s -> 1e-6 ph/cm2/s
    return out


def fit(grid_file, setup_name, out_file, lines_only=False):
    g = np.load(grid_file)
    lam, flux = g["lam"], g["flux"]
    if lines_only:
        from scipy.ndimage import median_filter
        size = int(LINES_ONLY_A / np.median(np.diff(lam))) | 1
        flux = flux - median_filter(flux, size=(1, 1, 1, size))
    S = setup(setup_name)
    c0 = F.cstat(S.n_bin, S.mu_bin)
    nx, nn, nd = flux.shape[:3]
    dC = np.zeros((nx, nn, nd, len(VGRID)))
    om = np.zeros_like(dC)
    for iv, v in enumerate(VGRID):
        lam_v = lam * (1 + v / C_KMS)
        T = np.array([S.fold(lam_v, flux[i, j, k]) for i in range(nx) for j in range(nn) for k in range(nd)])
        a, c = F.fit_norms(S.n_bin, S.mu_bin, T)
        a = np.asarray(a)
        d = np.where(a > 0, c0 - np.asarray(c), 0.0)                 # emission only (omeg >= 0)
        dC[..., iv] = d.reshape(nx, nn, nd)
        om[..., iv] = np.maximum(a, 0).reshape(nx, nn, nd)
    b = np.unravel_index(np.argmax(dC), dC.shape)
    best = {"xil": float(g["xil"][b[0]]), "nh_cm2": float(g["nh_cm2"][b[1]]), "den_cm3": float(g["den_cm3"][b[2]]),
            "v_kms": int(VGRID[b[3]]), "dC": float(dC[b]), "omeg": float(om[b])}
    best["line_fluxes_1e-6"] = line_fluxes(lam, flux[b[:3]] * om[b])
    prof_xi = dC.max(axis=(1, 2, 3))
    out = {"grid": str(grid_file), "setup": setup_name, "lines_only": lines_only, "C0": float(c0), "best": best,
           "dC_vs_xil": dict(zip(map(float, g["xil"]), map(float, prof_xi))),
           "dC_vs_v": dict(zip(map(int, VGRID), map(float, dC.max(axis=(0, 1, 2))))),
           "dC_vs_nh": dict(zip(map(float, g["nh_cm2"]), map(float, dC.max(axis=(0, 2, 3))))),
           "dC_vs_den": dict(zip(map(float, g["den_cm3"]), map(float, dC.max(axis=(0, 1, 3))))),
           "dC": dC.tolist(), "omeg": om.tolist(), "v_grid": VGRID.tolist()}
    Path(out_file).parent.mkdir(parents=True, exist_ok=True)
    Path(out_file).write_text(json.dumps(out))
    print(f"{setup_name}{' (lines only)' if lines_only else ''}: best log xi {best['xil']}, N_H {best['nh_cm2']:.0e}, n {best['den_cm3']:.0e}, "
          f"v {best['v_kms']:+d} km/s: dC {best['dC']:.2f}, omeg {best['omeg']:.3g}")
    print("  profile dC vs log xi: " + "  ".join(f"{x:g}:{d:.1f}" for x, d in out["dC_vs_xil"].items()))
    print("  profile dC vs v: " + "  ".join(f"{x:+d}:{d:.1f}" for x, d in out["dC_vs_v"].items() if x % 300 == 0))
    print("  profile dC vs N_H: " + "  ".join(f"{x:.0e}:{d:.1f}" for x, d in out["dC_vs_nh"].items()))
    print("  profile dC vs n: " + "  ".join(f"{x:.0e}:{d:.1f}" for x, d in out["dC_vs_den"].items()))
    print("  predicted line fluxes at best (1e-6 ph/cm2/s): " +
          ", ".join(f"{k} {v:.1f}" for k, v in best["line_fluxes_1e-6"].items() if abs(v) > 0.3))


def lion(sed_file):
    """Ionising luminosity L(13.6 eV - 13.6 keV), erg/s, of the SED as pion sees it (power law x its etau cutoffs).
    Computed here from the SED's SPEX parameters, not from SPEX `par show`: that luminosity table ignores the
    multiplicative etau components and overstated L by 42% (2019 pn M2) and 18% (2020), found 2026-12-08."""
    sed = json.loads(Path(sed_file).read_text())
    par = {}
    for ln in sed["spex"]:
        w = ln.split()
        if w[0] == "par":
            par[(int(w[2]), w[3])] = float(w[5])
    e = np.logspace(np.log10(0.0136), np.log10(13.6), 20001)
    ec, de = 0.5 * (e[1:] + e[:-1]), np.diff(e)
    h, c = 4.1357e-18, 2.998e10                                       # keV s, cm/s
    area = par[(1, "norm")] * 1e20                                    # bb emitting area, 1e16 m^2 -> cm^2
    n_bb = 2 * np.pi * ec ** 2 / (h ** 3 * c ** 2) / np.expm1(ec / par[(1, "t")]) * area        # ph/s/keV
    n_pl = par[(2, "norm")] * 1e44 * ec ** -par[(2, "gamm")]
    for k in (3, 4):                                                  # etau: exp(-tau0 * E^a)
        n_pl = n_pl * np.exp(-par[(k, "tau0")] * ec ** par[(k, "a")])
    l_bb, l_pl = [float((n * ec * de).sum() * 1.602e-9) for n in (n_bb, n_pl)]
    print(f"{sed_file}: L(13.6 eV - 13.6 keV) = {l_bb + l_pl:.3e} erg/s  (bb {l_bb:.2e}, power law {l_pl:.2e})")
    return l_bb + l_pl


if __name__ == "__main__":
    if sys.argv[1] == "fit":
        fit(sys.argv[2], sys.argv[3], sys.argv[4], lines_only="--lines-only" in sys.argv)
    elif sys.argv[1] == "lion":
        lion(sys.argv[2])
