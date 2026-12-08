#!/usr/bin/env python
"""Strictly simultaneous GTIs for an XMM EPIC-pn / NuSTAR observation pair (Phase D, 2019 SED).

The 2019 source flares by up to ~100x in minutes, and XMM and NuSTAR overlap for only about half of each
observation (0831791201/90501309002: 20.3 ks, 48% of the XMM GTI; 0831791701/90501309004: 24.0 ks, 56%; checked
2026-12-08). Spectra from the full observations therefore average different flux states, which drove a
NuSTAR/pn cross-normalisation of ~1.7 and opposite obs-2/obs-1 flux ratios in the joint fit.

Intersection of the pn STDGTI (clean event file) and the NuSTAR FPMA cleaned-event GTI (FPMB is nearly
identical; nuproducts applies its own GTI on top), in MJD (both clocks are TT), written back as
  products/<xmm>/pn/simult/gti_xmm.fits          START/STOP in XMM MET   (evselect: GTI(file,TIME))
  products/<nustar>/nustar/simult/gti_nustar.fits START/STOP in NuSTAR MET (nuproducts usrgtifile)
Usage: python simultaneous_gti.py <xmm_obsid> <nustar_obsid> [nustar_work_dir]
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

REPO = Path(__file__).resolve().parents[1]


def mjdref(h):
    return h["MJDREF"] if "MJDREF" in h else h["MJDREFI"] + h["MJDREFF"]


def write_gti(path, start, stop, ref_hdr):
    cols = [fits.Column(name="START", format="D", unit="s", array=start),
            fits.Column(name="STOP", format="D", unit="s", array=stop)]
    g = fits.BinTableHDU.from_columns(cols, name="STDGTI")
    for k in ("MJDREF", "MJDREFI", "MJDREFF", "TIMESYS", "TIMEUNIT", "TIMEREF", "TELESCOP"):
        if k in ref_hdr:
            g.header[k] = ref_hdr[k]
    g.header["HDUCLASS"] = "OGIP"
    g.header["HDUCLAS1"] = "GTI"
    path.parent.mkdir(parents=True, exist_ok=True)
    fits.HDUList([fits.PrimaryHDU(), g]).writeto(path, overwrite=True)


def main():
    xo, no = sys.argv[1], sys.argv[2]
    work = Path(sys.argv[3]) if len(sys.argv) > 3 else Path.home() / "nustar_work"
    x = fits.open(REPO / "products" / xo / "pn" / "pn_clean.evt")
    hx = x["EVENTS"].header
    gx = [e for e in x if e.name.startswith("STDGTI")][0].data
    n = fits.open(work / no / "pipe" / f"nu{no}A01_cl.evt")
    hn = n["EVENTS"].header
    gn = n["GTI"].data
    mx, mn = mjdref(hx), mjdref(hn)
    xa = np.c_[gx["START"], gx["STOP"]] / 86400 + mx
    na = np.c_[gn["START"], gn["STOP"]] / 86400 + mn
    seg = []
    for a, b in xa:
        for c, d in na:
            lo, hi = max(a, c), min(b, d)
            if hi > lo:
                seg.append((lo, hi))
    seg = np.array(sorted(seg))
    tot = float(np.sum(seg[:, 1] - seg[:, 0]) * 86400)
    write_gti(REPO / "products" / xo / "pn" / "simult" / "gti_xmm.fits", (seg[:, 0] - mx) * 86400,
              (seg[:, 1] - mx) * 86400, hx)
    g = REPO / "products" / no / "nustar" / "simult" / "gti_nustar.fits"
    write_gti(g, (seg[:, 0] - mn) * 86400, (seg[:, 1] - mn) * 86400, hn)
    with fits.open(g, mode="update") as h:
        h[1].name = "GTI"                                         # NuSTARDAS reads extension GTI
    print(f"{xo} / {no}: {len(seg)} simultaneous intervals, {tot / 1e3:.1f} ks")


if __name__ == "__main__":
    main()
