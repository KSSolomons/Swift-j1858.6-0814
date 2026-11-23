#!/usr/bin/env python
"""Sanity checks for extracted pn and RGS spectra (run after 05_ and 03b_ extraction scripts).

Catches the problems found in Phase A (docs/phase_a_results.md):
  pn  * region keyword (DSS RAWX) equals the configured source / background region
      * BACKSCAL ratio src/bkg equals the column ratio (catches corrupted DSS -> wrong BACKSCAL)
      * EXPOSURE consistent with the interval GTI on-time (x live fraction)
      * background rate per column consistent between intervals (catches biased selections)
  RGS * source spectra are TOTAL counts (HDUCLAS2 != NET, no negative counts) -> C-stat valid
      * exposure ratio RGS/pn per interval consistent across intervals (same time selection)
Exit status 1 if any check fails.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

REPO = Path(__file__).resolve().parents[1]
INTERVALS = ["Full", "Persistent", "Shallow", "Dipping", "Eclipse", "Dipping_LowFlux", "Dipping_HighFlux"]


def read_sas_common():
    txt = (REPO / "scripts" / "sas_common.sh").read_text()
    def grab(key):
        line = [ln for ln in txt.splitlines() if ln.startswith(key + "=")][0]
        a, b = line.split("[")[1].split("]")[0].split(":")
        return int(a), int(b)
    return grab("SRC_RAWX_FILTER_STD"), grab("BKG_RAWX_FILTER")


def dss(h, col):
    for k in h:
        if k.startswith("DSTYP") and h[k] == col:
            return h.get("DSVAL" + k[5:])
    return None


def ncols(r, flagged=(1,)):
    return sum(1 for c in range(r[0], r[1] + 1) if c not in flagged)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--obsid", default="0865600201")
    args = ap.parse_args()
    root = REPO / "products" / args.obsid
    spec = root / "pn" / "spec"
    gti_summary = json.load(open(root / "gti" / "intervals_summary.json"))["intervals"]
    src_r, bkg_r = read_sas_common()
    fails, rows = [], []

    def fail(msg):
        fails.append(msg)
        print("  FAIL", msg)

    print(f"pn: expecting SRC RAWX {src_r}, BKG RAWX {bkg_r}")
    with fits.open(root / "pn" / "pn_clean.evt") as h:
        live = h["EVENTS"].header["LIVETIME"] / h["EVENTS"].header["ONTIME"]
    bkg_rates = {}
    pn_exp = {}
    for name in INTERVALS:
        s = spec / ("pn_source_spectrum.fits" if name == "Full" else f"pn_source_{name}.fits")
        b = spec / ("pn_bkg_spectrum.fits" if name == "Full" else f"pn_bkg_{name}.fits")
        if not s.exists() or not b.exists():
            fail(f"pn {name}: missing {s.name if not s.exists() else b.name}")
            continue
        hs, hb = fits.getheader(s, "SPECTRUM"), fits.getheader(b, "SPECTRUM")
        cs, cb = fits.getdata(s, "SPECTRUM")["COUNTS"], fits.getdata(b, "SPECTRUM")["COUNTS"]
        print(f"pn {name}: src RAWX={dss(hs, 'RAWX')!r} bkg RAWX={dss(hb, 'RAWX')!r} EXPOSURE={hs['EXPOSURE']:.1f}")
        if dss(hs, "RAWX") != f"{src_r[0]}:{src_r[1]}":
            fail(f"pn {name}: source DSS RAWX {dss(hs, 'RAWX')!r} != {src_r[0]}:{src_r[1]}")
        if dss(hb, "RAWX") != f"{bkg_r[0]}:{bkg_r[1]}":
            fail(f"pn {name}: background DSS RAWX {dss(hb, 'RAWX')!r} != {bkg_r[0]}:{bkg_r[1]}")
        ratio = hs["BACKSCAL"] / hb["BACKSCAL"]
        want = ncols(src_r) / ncols(bkg_r)
        if abs(ratio / want - 1) > 0.05:
            fail(f"pn {name}: BACKSCAL ratio {ratio:.2f}, expected ~{want:.2f} from column counts")
        ont = gti_summary.get(name, {}).get("ontime_s")
        if ont and abs(hs["EXPOSURE"] / (ont * live) - 1) > 0.02:
            fail(f"pn {name}: EXPOSURE {hs['EXPOSURE']:.0f} vs GTI on-time x live {ont * live:.0f}")
        pn_exp[name] = hs["EXPOSURE"]
        bkg_rates[name] = (cb.sum() / hb["EXPOSURE"] / ncols(bkg_r), np.sqrt(cb.sum()) / hb["EXPOSURE"] / ncols(bkg_r))
        rows.append((name, cs.sum(), cb.sum()))
    if bkg_rates:
        ref = bkg_rates.get("Full", next(iter(bkg_rates.values())))[0]
        for name, (r, e) in bkg_rates.items():
            z = (r - ref) / max(e, 1e-9)
            flag = "" if abs(z) < 4 else "  <-- inconsistent"
            print(f"   bkg rate/col {name:17s} {r:.5f} +- {e:.5f}  ({z:+.1f} sigma vs Full){flag}")
            if abs(z) >= 4 and name != "Eclipse":
                fail(f"pn {name}: background rate per column {z:+.1f} sigma from Full (biased time selection?)")

    rgs = root / "rgs"
    rgs_exp = {}
    for name in INTERVALS:
        d, stem = ((rgs / "flux_resolved" / name.split("_")[1], name.split("_")[1]) if name.startswith("Dipping_")
                   else (rgs / "time_intervals" / name, name))
        for inst in (1, 2):
            for order in (1, 2):
                f = d / f"rgs{inst}_src_o{order}_{stem}.fits"
                if not f.exists():
                    fail(f"rgs{inst} o{order} {name}: missing {f.relative_to(root)}")
                    continue
                h = fits.getheader(f, "SPECTRUM")
                c = fits.getdata(f, "SPECTRUM")["COUNTS"]
                if h.get("HDUCLAS2") == "NET" or (c < 0).any():
                    fail(f"rgs{inst} o{order} {name}: NET spectrum ({(c < 0).sum()} negative channels); "
                         f"re-extract with bkgcorrect=no")
                if order == 1:
                    rgs_exp[(inst, name)] = h["EXPOSURE"]
    for inst in (1, 2):
        rat = {n: rgs_exp[(inst, n)] / pn_exp[n] for n in INTERVALS if (inst, n) in rgs_exp and n in pn_exp}
        if rat:
            med = np.median(list(rat.values()))
            print(f"RGS{inst}/pn exposure ratio: " + ", ".join(f"{n} {v:.3f}" for n, v in rat.items()))
            for n, v in rat.items():
                if abs(v / med - 1) > 0.05:
                    fail(f"rgs{inst} {n}: RGS/pn exposure ratio {v:.3f} vs median {med:.3f} (different time selection?)")

    print(f"\n{len(fails)} failure(s)")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
