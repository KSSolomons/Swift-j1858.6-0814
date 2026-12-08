#!/usr/bin/env python
"""Phase D2: SPEX pion EMISSION spectra on a (log xi, N_H, n_H) grid, ionised by a given broadband SED.

The emitter is pure emission: pion with fcov = 0 (no absorption of the line of sight) and omeg = 1, added to the
SED components (com rel), so pion computes its ionisation balance from that SED. The SPEX energy grid must span
the whole ionising range: on a 5-35 A grid pion emitted ~10x less, with different line ratios (2026-12-07 test),
so the grid is log 1e-4 - 1e3 keV, 200 000 bins (dlambda ~ 0.0016 A at 20 A, well below the RGS resolution).
Each grid point: model with pion minus the SED alone (one SED-only run), 5-40 A, ph m^-2 s^-1 A^-1 at Earth for
omeg = 1, rms velocity V_RMS (100 km/s; extra broadening and the bulk velocity are applied when fitting).

SED file (JSON): {"dist_kpc": 13.0, "spex": ["com bb", "par 1 1 t v 0.64", ...], "ncomp": k,
                  "pion_rel": {"1": [], "2": [3, 4]}, "notes": ..}; the k SED components come first; pion is
                  added as component k + 1 and appended to each additive component's multiplier list.
`sed_from_xspec` writes one from an XSPEC bbodyrad + powerlaw continuum (unabsorbed), with the power law cut
by exp(-E_LOW/E) and exp(-E/E_HIGH) (etau components) so it does not run to 1e-4 and 1e3 keV unchecked.

Usage:
  python pion_emission_grid.py sed-xspec <continuum.json> <out_sed.json> [--elow 0.1] [--ehigh 100]
  python pion_emission_grid.py grid <sed.json> <outdir> [--nproc 12] [--xil 1,1.25,...] [--nh 1e21,...] [--den 1e10,...]
Output: <outdir>/pion_grid.npz (lam, flux[n_xi, n_nh, n_den, n_lam], xil, nh_cm2, den_cm3), <outdir>/runs/*.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

XIL = np.round(np.arange(0.0, 4.01, 0.25), 2)            # log xi (erg cm s^-1)
NH_CM2 = np.array([1e21, 1e22, 1e23])
DEN_CM3 = np.array([1e10, 1e13])                         # Buisson et al. 2020: n > 1.5e11 cm^-3
V_RMS = 100.0
LAM_RANGE = (5.0, 40.0)
EGRID = "egrid log 1e-4:1e3 200000 kev"


def spex_env():
    spex90 = os.environ.get("SPEX90", str(Path.home() / "miniforge3/envs/spex/opt/spex"))
    return dict(os.environ, SPEX90=spex90, LD_LIBRARY_PATH=f"{spex90}/lib", OMP_NUM_THREADS="1", SPEX_NCORE="1",
                PATH=f"{spex90}/bin:" + os.environ.get("PATH", ""))


def sed_from_xspec(cont: dict, dist_kpc=13.0, e_low=0.1, e_high=100.0):
    """XSPEC bbodyrad (norm = R_km^2 / D_10^2) + powerlaw (ph cm^-2 s^-1 keV^-1 at 1 keV) -> SPEX lines."""
    d10 = dist_kpc / 10.0
    r_m = np.sqrt(cont["bb_norm"]["value"]) * d10 * 1e3
    area = 4 * np.pi * r_m ** 2 / 1e16                       # SPEX bb norm: emitting area in 1e16 m^2
    d_cm = dist_kpc * 3.0857e21
    pnorm = cont["pow_norm"]["value"] * 4 * np.pi * d_cm ** 2 / 1e44   # SPEX pow norm: 1e44 ph/s/keV at 1 keV
    lines = ["com bb", "com pow", "com etau", "com etau", "com rel 2 3,4",
             f"par 1 1 t v {cont['bb_kT']['value']:.6g}", f"par 1 1 norm v {area:.6g}",
             f"par 1 2 gamm v {cont['pow_gamma']['value']:.6g}", f"par 1 2 norm v {pnorm:.6g}",
             f"par 1 3 tau0 v {e_low:.6g}", "par 1 3 a v -1",          # exp(-E_low / E)
             f"par 1 4 tau0 v {1.0 / e_high:.6g}", "par 1 4 a v 1"]    # exp(-E / E_high)
    return {"dist_kpc": dist_kpc, "spex": lines, "ncomp": 4, "pion_rel": {"1": [], "2": [3, 4]},
            "notes": f"bbodyrad + powerlaw (unabsorbed), power law x exp(-{e_low}/E) x exp(-E/{e_high})"}


def com_text(sed, extra, dump):
    k = sed["ncomp"] + 1
    # pion_rel: {additive component: [its multiplicative components]}. pion must be added to the SAME com rel
    # line: a second `com rel c k` REPLACES c's relations (tested 2026-12-07: it dropped the power-law cutoffs).
    rel = sed["pion_rel"]
    lines = [f"dist {sed['dist_kpc']} kpc", EGRID] + sed["spex"]
    if extra is not None:
        xil, nh, den = extra
        lines += ["com pion"] + [f"com rel {c} " + ",".join(str(m) for m in list(ms) + [k]) for c, ms in rel.items()] + [
            f"par 1 {k} fcov v 0.0", f"par 1 {k} omeg v 1.0", f"par 1 {k} v v {V_RMS}",
            f"par 1 {k} nh v {nh / 1e24:.6g}", f"par 1 {k} xil v {xil:.4f}", f"par 1 {k} hden v {den / 1e14:.6g}"]
        # optional extra pion settings from the SED file, e.g. abundances: "par 1 {k} 07 v 3" (N at 3x solar)
        lines += [ln.format(k=k) for ln in sed.get("pion_extra", [])]
    lines += ["calc", "par show", "plot dev null", "plot type model", "plot ux a", "plot uy pa",
              f"plot adum {dump} over", "q"]
    return "\n".join(lines) + "\n"


HC_KEV_A = 12.398419843  # h c in keV A


def run_one(args):
    sed, extra, wdir, tag = args
    wdir = Path(wdir)
    wdir.mkdir(parents=True, exist_ok=True)
    text = com_text(sed, extra, tag)
    done = (wdir / f"{tag}.out").exists() and (wdir / f"{tag}.qdp").exists() and \
        (wdir / f"{tag}.com").exists() and (wdir / f"{tag}.com").read_text() == text
    if not done:                                       # reuse a finished run (.out is written only after SPEX exits)
        (wdir / f"{tag}.com").write_text(text)
        p = subprocess.run(["spex"], input=text, cwd=wdir, env=spex_env(), capture_output=True, text=True,
                           timeout=7200)
        (wdir / f"{tag}.out").write_text(p.stdout)
    # SPEX `plot adum` of a model writes column 4 as LOG10(ph m^-2 s^-1 keV^-1), whatever `plot ux`/`plot uy` say
    # (tested 2026-12-08 with a power law of known flux; `plot uy pa` is ignored): convert to linear ph m^-2 s^-1 A^-1
    a = np.loadtxt(wdir / f"{tag}.qdp", skiprows=1, usecols=(0, 3))
    sel = (a[:, 0] >= LAM_RANGE[0]) & (a[:, 0] <= LAM_RANGE[1])
    o = np.argsort(a[sel, 0])
    lam = a[sel, 0][o]
    return tag, lam, 10.0 ** a[sel, 1][o] * HC_KEV_A / lam ** 2


def grid(sed_file, outdir, nproc, XIL=XIL, NH_CM2=NH_CM2, DEN_CM3=DEN_CM3):
    sed = json.loads(Path(sed_file).read_text())
    outdir = Path(outdir)
    runs = outdir / "runs"
    jobs = [(sed, None, runs, "sed")]
    for i, x in enumerate(XIL):
        for j, nh in enumerate(NH_CM2):
            for k, den in enumerate(DEN_CM3):
                jobs.append((sed, (x, nh, den), runs, f"p_{i}_{j}_{k}"))
    res = {}
    with ProcessPoolExecutor(nproc) as ex:
        for n, (tag, lam, f) in enumerate(ex.map(run_one, jobs), 1):
            res[tag] = (lam, f)
            if n % 10 == 0:
                print(f"  {n}/{len(jobs)}", flush=True)
    lam, f0 = res["sed"]
    flux = np.zeros((len(XIL), len(NH_CM2), len(DEN_CM3), len(lam)))
    for i in range(len(XIL)):
        for j in range(len(NH_CM2)):
            for k in range(len(DEN_CM3)):
                l2, f = res[f"p_{i}_{j}_{k}"]
                if len(l2) != len(lam) or np.max(np.abs(l2 - lam)) > 1e-9:
                    raise RuntimeError("wavelength grids differ")
                flux[i, j, k] = f - f0
    np.savez_compressed(outdir / "pion_grid.npz", lam=lam, flux=flux, sed_flux=f0, xil=XIL, nh_cm2=NH_CM2,
                        den_cm3=DEN_CM3, v_rms=V_RMS, sed=json.dumps(sed))
    print(f"wrote {outdir / 'pion_grid.npz'}: {flux.shape}; min emission {flux.min():.3g} (negative = net absorption)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["sed-xspec", "grid"])
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--elow", type=float, default=0.1)
    ap.add_argument("--ehigh", type=float, default=100.0)
    ap.add_argument("--dist", type=float, default=13.0)
    ap.add_argument("--nproc", type=int, default=12)
    ap.add_argument("--xil", help="log xi values, comma-separated (default 0-4 in 0.25)")
    ap.add_argument("--nh", help="N_H values in cm^-2, comma-separated (default 1e21,1e22,1e23)")
    ap.add_argument("--den", help="n_H values in cm^-3, comma-separated (default 1e10,1e13)")
    a = ap.parse_args()
    if a.mode == "sed-xspec":
        sed = sed_from_xspec(json.loads(Path(a.a).read_text()), a.dist, a.elow, a.ehigh)
        sed["source"] = a.a
        Path(a.b).parent.mkdir(parents=True, exist_ok=True)
        Path(a.b).write_text(json.dumps(sed, indent=1))
        print("\n".join(sed["spex"]))
    else:
        arr = lambda t, d: d if t is None else np.array([float(x) for x in t.split(",")])   # noqa: E731
        grid(a.a, a.b, a.nproc, arr(a.xil, XIL), arr(a.nh, NH_CM2), arr(a.den, DEN_CM3))


if __name__ == "__main__":
    main()
