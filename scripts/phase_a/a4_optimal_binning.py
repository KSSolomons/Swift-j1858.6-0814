#!/usr/bin/env python
"""Phase A4: optimal binning (Kaastra & Bleeker 2016) for every pn and RGS spectrum.

Runs `ftgrouppha grouptype=opt` (HEASoft, env henv) on the UNGROUPED source spectra and writes
new files to products/<obsid>/phase_a/a4/ -- the existing *_grp.pha files are not touched.
Reports per spectrum:
  * channels in the fit band, number of optimal groups, and min-20 groups for comparison
  * median group width relative to the instrument FWHM, measured from each RMF's line-spread
    function (pn timing mode: ~115 eV at 1 keV, ~230 eV at 6 keV -- about 1.5-2x the imaging-mode
    rule of thumb).  Optimal binning should sit at ~1/3-1/2 FWHM where counts allow
  * W-stat hazard: number of groups with zero background counts (XSPEC's cstat with a
    background becomes W-stat, which is biased when background groups are empty)

Run with the henv environment active (needs ftgrouppha on PATH):
    python scripts/phase_a/a4_optimal_binning.py
Rerun it after any re-extraction; it only depends on the spectrum/response file names.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
from astropy.io import fits

REPO = Path(__file__).resolve().parents[2]
HC = 12.398419843

PN_SETS = {  # name: (src, bkg, rmf) relative to pn/spec
    "Full": ("pn_source_spectrum.fits", "pn_bkg_spectrum.fits", "pn_rmf.rmf"),
    "Persistent": ("pn_source_Persistent.fits", "pn_bkg_Persistent.fits", "pn_rmf_Persistent.rmf"),
    "Shallow": ("pn_source_Shallow.fits", "pn_bkg_Shallow.fits", "pn_rmf_Shallow.rmf"),
    "Dipping": ("pn_source_Dipping.fits", "pn_bkg_Dipping.fits", "pn_rmf_Dipping.rmf"),
    "Eclipse": ("pn_source_Eclipse.fits", "pn_bkg_Eclipse.fits", "pn_rmf_Eclipse.rmf"),
    "Dipping_LowFlux": ("pn_source_Dipping_LowFlux.fits", "pn_bkg_Dipping_LowFlux.fits", "pn_rmf_Dipping_LowFlux.rmf"),
    "Dipping_HighFlux": ("pn_source_Dipping_HighFlux.fits", "pn_bkg_Dipping_HighFlux.fits", "pn_rmf_Dipping_HighFlux.rmf"),
}
RGS_SETS = {"Full": "time_intervals/Full", "Persistent": "time_intervals/Persistent",
            "Shallow": "time_intervals/Shallow", "Dipping": "time_intervals/Dipping",
            "Dipping_LowFlux": "flux_resolved/LowFlux", "Dipping_HighFlux": "flux_resolved/HighFlux"}
PN_BAND = (0.7, 10.0)    # keV
RGS_BAND = (7.0, 36.0)   # A


def run(cmd):
    env = dict(os.environ, HEADASNOQUERY="1", HEADASPROMPT="/dev/null")
    r = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if r.returncode:
        raise RuntimeError(f"{' '.join(cmd)}\n{r.stdout}\n{r.stderr}")


def group(src, rmf, bkg, out, kind, scale=None):
    args = ["ftgrouppha", f"infile={src}", f"outfile={out}", f"grouptype={kind}", f"respfile={rmf}", "clobber=yes"]
    if bkg is not None:
        args.append(f"backfile={bkg}")
    if scale is not None:
        args.append(f"groupscale={scale}")
    run(args)


def fwhm_curve(rmf, n=40):
    """FWHM (keV) of the main peak of the RMF line-spread function, sampled on n energies.

    Returns (energies, fwhm) for interpolation.  Works for pn (channels increase with E) and
    RGS (channels increase with wavelength).
    """
    with fits.open(rmf) as h:
        m = h["MATRIX"].data
        eb = h["EBOUNDS"].data
        first = int(eb["CHANNEL"][0])
        ec = 0.5 * (np.asarray(eb["E_MIN"], float) + np.asarray(eb["E_MAX"], float))
        emid = 0.5 * (m["ENERG_LO"] + m["ENERG_HI"])
        rows = np.unique(np.linspace(0, len(m) - 1, n).astype(int))
        es, fw = [], []
        for i in rows:
            row = np.zeros(len(eb))
            fch = np.atleast_1d(m["F_CHAN"][i])
            nch = np.atleast_1d(m["N_CHAN"][i])
            r = np.asarray(m["MATRIX"][i], float)
            k = 0
            for g in range(int(np.atleast_1d(m["N_GRP"][i])[0])):
                a, b = int(fch[g]) - first, int(nch[g])
                row[a:a + b] += r[k:k + b]
                k += b
            near = np.abs(ec - emid[i]) < 0.1 * emid[i] + 0.05
            if not near.any() or row[near].max() <= 0:
                continue
            j = np.where(near)[0][np.argmax(row[near])]
            half = row[j] / 2
            lo = j
            while lo > 0 and row[lo] > half:
                lo -= 1
            hi = j
            while hi < len(row) - 1 and row[hi] > half:
                hi += 1
            es.append(emid[i])
            fw.append(abs(ec[hi] - ec[lo]))
    o = np.argsort(es)
    return np.array(es)[o], np.array(fw)[o]


def channel_energies(rmf):
    with fits.open(rmf) as h:
        eb = h["EBOUNDS"].data
        return np.asarray(eb["E_MIN"], float), np.asarray(eb["E_MAX"], float)


def groups(pha):
    """Return list of (first, last) channel index for each group (GROUPING: 1 starts a group)."""
    with fits.open(pha) as h:
        d = h["SPECTRUM"].data
        g = np.asarray(d["GROUPING"]) if "GROUPING" in d.columns.names else np.ones(len(d), int)
        q = np.asarray(d["QUALITY"]) if "QUALITY" in d.columns.names else np.zeros(len(d), int)
    starts = np.where(g == 1)[0]
    ends = np.r_[starts[1:] - 1, len(g) - 1]
    return list(zip(starts, ends)), q


def summarize(pha, rmf, bkg, band, wave):
    emin, emax = channel_energies(rmf)
    fe, ff = fwhm_curve(rmf)
    gr, q = groups(pha)
    with fits.open(bkg) as h:
        bc = np.asarray(h["SPECTRUM"].data["COUNTS"])
    with fits.open(pha) as h:
        sc = np.asarray(h["SPECTRUM"].data["COUNTS"])
    widths, rel, zero_b, zero_s, n = [], [], 0, 0, 0
    for a, b in gr:
        lo, hi = min(emin[a:b + 1].min(), emax[a:b + 1].min()), max(emin[a:b + 1].max(), emax[a:b + 1].max())
        e_c = 0.5 * (lo + hi)
        if q[a] != 0:
            continue
        fwhm_e = np.interp(e_c, fe, ff)
        if wave:
            if not (band[0] <= HC / e_c <= band[1]):
                continue
            w = HC / lo - HC / hi
            fwhm = HC / e_c ** 2 * fwhm_e
        else:
            if not (band[0] <= e_c <= band[1]):
                continue
            w = hi - lo
            fwhm = fwhm_e
        n += 1
        widths.append(w)
        rel.append(w / fwhm)
        zero_s += int(sc[a:b + 1].sum() == 0)
        zero_b += int(bc[a:b + 1].sum() == 0)
    rel = np.array(rel)
    return {"n_groups_in_band": n, "median_width": float(np.median(widths)),
            "median_width_over_fwhm": float(np.median(rel)), "max_width_over_fwhm": float(rel.max()),
            "frac_groups_wider_than_half_fwhm": float((rel > 0.5).mean()),
            "groups_zero_src_counts": zero_s, "groups_zero_bkg_counts": zero_b}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--obsid", default="0865600201")
    args = ap.parse_args()
    if shutil.which("ftgrouppha") is None:
        raise SystemExit("ftgrouppha not on PATH: activate the henv environment (HEASoft) first")
    root = REPO / "products" / args.obsid
    out = root / "phase_a" / "a4"
    report = {"pn": {}, "rgs": {}}

    pn_spec = root / "pn" / "spec"
    (out / "pn").mkdir(parents=True, exist_ok=True)
    for name, (s, b, r) in PN_SETS.items():
        src, bkg, rmf = pn_spec / s, pn_spec / b, pn_spec / r
        if not src.exists():
            print(f"pn {name}: missing {src}")
            continue
        res = {"src": str(src.relative_to(REPO)), "bkg": str(bkg.relative_to(REPO)), "rmf": str(rmf.relative_to(REPO))}
        for kind, scale in (("opt", None), ("min", 20)):
            o = out / "pn" / f"pn_{name}_{kind}{scale or ''}.pha"
            group(src, rmf, bkg, o, kind, scale)
            res[f"{kind}{scale or ''}"] = summarize(o, rmf, bkg, PN_BAND, wave=False)
        report["pn"][name] = res
        print(f"pn  {name:17s} opt: {res['opt']['n_groups_in_band']:4d} groups, median width/FWHM "
              f"{res['opt']['median_width_over_fwhm']:.2f} (max {res['opt']['max_width_over_fwhm']:.2f}), zero-bkg groups {res['opt']['groups_zero_bkg_counts']:4d} | "
              f"min20: {res['min20']['n_groups_in_band']:4d} groups, width/FWHM {res['min20']['median_width_over_fwhm']:.2f}")

    rgs = root / "rgs"
    (out / "rgs").mkdir(parents=True, exist_ok=True)
    for name, d in RGS_SETS.items():
        stem = Path(d).name
        for inst in (1, 2):
            for order in (1, 2):
                src = rgs / d / f"rgs{inst}_src_o{order}_{stem}.fits"
                rmf = rgs / d / f"rgs{inst}_o{order}_{stem}.rmf"
                bkg = rgs / d / f"rgs{inst}_bkg_o{order}_{stem}.fits"
                if not bkg.exists():  # one HighFlux file is upper-case
                    alt = rgs / d / f"RGS{inst}_BKG_O{order}_{stem.upper()}.FITS"
                    bkg = alt if alt.exists() else bkg
                if not (src.exists() and rmf.exists() and bkg.exists()):
                    print(f"rgs{inst} o{order} {name}: missing input")
                    continue
                key = f"rgs{inst}_o{order}_{name}"
                res = {"src": str(src.relative_to(REPO)), "bkg": str(bkg.relative_to(REPO))}
                for kind, scale in (("opt", None), ("min", 20)):
                    o = out / "rgs" / f"{key}_{kind}{scale or ''}.pha"
                    group(src, rmf, bkg, o, kind, scale)
                    res[f"{kind}{scale or ''}"] = summarize(o, rmf, bkg, RGS_BAND, wave=True)
                report["rgs"][key] = res
                print(f"{key:28s} opt: {res['opt']['n_groups_in_band']:4d} groups, width/FWHM "
                      f"{res['opt']['median_width_over_fwhm']:.2f} (max {res['opt']['max_width_over_fwhm']:.2f}), zero-src {res['opt']['groups_zero_src_counts']:4d}, "
                      f"zero-bkg {res['opt']['groups_zero_bkg_counts']:4d} | min20: {res['min20']['n_groups_in_band']:4d}"
                      f" groups, width/FWHM {res['min20']['median_width_over_fwhm']:.2f}")

    with open(out / "a4_binning_summary.json", "w") as f:
        json.dump(report, f, indent=1)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
