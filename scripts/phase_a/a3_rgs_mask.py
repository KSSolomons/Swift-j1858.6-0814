#!/usr/bin/env python
"""Phase A3: RGS coverage mask for the line search.

For RGS1/RGS2 (order 1, optionally 2), per channel:
  * effective area from the response, for a flat-in-wavelength source (the RGS RMFs include
    the effective area), divided by the channel width -> cm^2
  * QUALITY from every interval's source spectrum (union)
Then mask bits:
   1  outside the usable band (default 7-36 A)
   2  dead channel: QUALITY != 0 in any interval, area < LOW_FRAC x running median, or a hot-pixel
      spike in the local background (rgs/bkg_spikes.json from scripts/smooth_rgs_bkg.py).
      Mostly single bad/hot columns removed by rgsproc; the response already has ~zero area
      there, so these channels are simply ignored in fits (no padding).
   4  gap: a contiguous run of dead channels >= GAP_MIN_A (dead CCD, chip gaps), padded by
      PAD_A each side so a Gaussian is never centred on half a line.  Hard mask.
   8  flag: within PAD_A of a narrow dead-column run, or an area dip LOW_FRAC..DIP_FRAC below
      the running median (cool columns etc.) -- instrumental structure that can mimic lines.
  16  flag: ISM absorption-edge region.
Scan rule: line centres are not scanned where bits 1|4 are set; bit-2 channels are ignored
in every fit; a candidate whose +-0.1 A window touches bits 2|8|16 must pass the C6 checks
(seen in both RGS / both orders) before it is believed.

Outputs products/<obsid>/phase_a/a3/:
  rgs{1,2}_o{n}_mask.csv   channel, lambda_lo, lambda_hi, area_cm2, quality_any, bits
  a3_mask_summary.json     masked/flagged wavelength ranges + line coverage table
  a3_rgs_coverage.png
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from scipy import ndimage

REPO = Path(__file__).resolve().parents[2]
HC = 12.398419843  # keV A

BAND = (7.0, 36.0)
LOW_FRAC = 0.5
DIP_FRAC = 0.85
MEDIAN_WIN_A = 1.0
PAD_A = 0.05
GAP_MIN_A = 0.1
ISM_EDGES = {"Ne K": (14.2, 14.4), "Fe L": (17.1, 17.6), "O K": (22.8, 23.6), "N K": (30.8, 31.4)}

LINES = [  # name, lambda (A) -- plan section 1
    ("N VII Lya", 24.78), ("O VII He-a f", 22.10), ("O VII He-a i", 21.80), ("O VII He-a r", 21.60),
    ("O VIII Lya", 18.97), ("Fe XVII 17.05", 17.05), ("Fe XVII 15.01", 15.01), ("Ne IX He-a r", 13.45),
    ("Ne X Lya", 12.13), ("Mg XI He-a", 9.17), ("Mg XII Lya", 8.42), ("Si XIII He-a", 6.65),
    ("Si XIV Lya", 6.18),
]
INTERVAL_DIRS = ["time_intervals/Full", "time_intervals/Persistent", "time_intervals/Shallow",
                 "time_intervals/Dipping", "flux_resolved/HighFlux", "flux_resolved/LowFlux"]


def channel_area(rmf_path):
    with fits.open(rmf_path) as h:
        m = h["MATRIX"].data
        eb = h["EBOUNDS"].data
        nch = len(eb)
        first_ch = int(h["EBOUNDS"].data["CHANNEL"][0])
        area = np.zeros(nch)
        lam_lo_e = HC / m["ENERG_HI"]
        lam_hi_e = HC / m["ENERG_LO"]
        dlam_e = lam_hi_e - lam_lo_e
        for i in range(len(m)):
            ngrp = int(np.atleast_1d(m["N_GRP"][i])[0]) if np.ndim(m["N_GRP"][i]) else int(m["N_GRP"][i])
            fch = np.atleast_1d(m["F_CHAN"][i])
            nchn = np.atleast_1d(m["N_CHAN"][i])
            row = np.asarray(m["MATRIX"][i], float)
            k = 0
            for g in range(ngrp):
                s = int(fch[g]) - first_ch
                n = int(nchn[g])
                area[s:s + n] += row[k:k + n] * dlam_e[i]
                k += n
        lam_lo = HC / eb["E_MAX"]
        lam_hi = HC / eb["E_MIN"]
        width = lam_hi - lam_lo
        return eb["CHANNEL"], lam_lo, lam_hi, area / width


def ranges_from_bits(lam_lo, lam_hi, flag):
    out = []
    order = np.argsort(lam_lo)
    lo, hi, f = lam_lo[order], lam_hi[order], flag[order]
    start = None
    for i in range(len(f)):
        if f[i] and start is None:
            start = lo[i]
        if start is not None and (not f[i] or i == len(f) - 1):
            out.append((round(float(start), 3), round(float(hi[i - 1] if not f[i] else hi[i]), 3)))
            start = None
    return out


def build(rgs_dir, inst, order, out):
    tag = f"rgs{inst}_o{order}"
    stems = {1: "R1S004", 2: "R2S005"}
    # rgsproc products of the whole observation (source-list id differs per ObsID: 001, 003, ...)
    rmf = sorted(rgs_dir.glob(f"P*{stems[inst]}RSPMAT{order}0*.FIT"))[0]
    ch, lam_lo, lam_hi, area = channel_area(rmf)
    lam_c = 0.5 * (lam_lo + lam_hi)
    order_idx = np.argsort(lam_c)
    dl = np.median(np.diff(lam_c[order_idx]))

    quality = np.zeros(len(ch), int)
    used = []
    full_spec = sorted(rgs_dir.glob(f"P*{stems[inst]}SRSPEC{order}0*.FIT"))[0]
    specs = [full_spec] + [rgs_dir / d / f"rgs{inst}_src_o{order}_{Path(d).name}.fits" for d in INTERVAL_DIRS]
    for s in specs:
        if s.exists():
            with fits.open(s) as h:
                q = np.asarray(h["SPECTRUM"].data["QUALITY"])
                quality |= (q != 0).astype(int)
                used.append(str(s.relative_to(REPO)))

    # running median of area in wavelength order, ignoring zero-area channels
    a_sorted = area[order_idx]
    good = a_sorted > 0
    win = max(3, int(MEDIAN_WIN_A / dl)) | 1
    a_fill = np.interp(np.arange(len(a_sorted)), np.where(good)[0], a_sorted[good])
    med_sorted = ndimage.median_filter(a_fill, size=win, mode="nearest")
    med = np.empty_like(med_sorted)
    med[order_idx] = med_sorted
    ratio = np.where(med > 0, area / med, 0)

    bits = np.zeros(len(ch), int)
    bits[(lam_c < BAND[0]) | (lam_c > BAND[1])] |= 1
    dead = (quality > 0) | (ratio < LOW_FRAC)
    # hot-pixel spikes found in the local background by scripts/smooth_rgs_bkg.py: treat as dead channels
    spk_file = rgs_dir / "bkg_spikes.json"
    if spk_file.exists():
        for lo, hi in json.load(open(spk_file))["spikes_A"].get(f"rgs{inst}_o{order}", []):
            dead |= (lam_hi >= lo) & (lam_lo <= hi)
    bits[dead] |= 2
    bits[(ratio >= LOW_FRAC) & (ratio < DIP_FRAC)] |= 8
    for lo, hi in ISM_EDGES.values():
        bits[(lam_c >= lo) & (lam_c <= hi)] |= 16

    # split dead runs into gaps (>= GAP_MIN_A, hard mask + pad) and narrow dead columns (flag around)
    pad = max(int(round(PAD_A / dl)), 1)
    dead_s = dead[order_idx]
    lab, nlab = ndimage.label(dead_s)
    gap_s = np.zeros_like(dead_s)
    narrow_s = np.zeros_like(dead_s)
    for k in range(1, nlab + 1):
        run = lab == k
        if run.sum() * dl >= GAP_MIN_A:
            gap_s |= run
        else:
            narrow_s |= run
    gap_s = ndimage.binary_dilation(gap_s, iterations=pad)
    near_s = ndimage.binary_dilation(narrow_s, iterations=pad) & ~narrow_s
    for arr, bit in ((gap_s, 4), (near_s, 8)):
        full = np.empty_like(arr)
        full[order_idx] = arr
        bits[full] |= bit

    masked = (bits & 5) > 0
    flagged = ((bits & 26) > 0) & ~masked
    np.savetxt(out / f"{tag}_mask.csv",
               np.column_stack([ch, lam_lo, lam_hi, area, quality, bits]),
               fmt=["%d", "%.5f", "%.5f", "%.4f", "%d", "%d"], delimiter=",",
               header="channel,lambda_lo_A,lambda_hi_A,area_cm2,quality_any,bits", comments="")

    inband = (lam_c >= BAND[0]) & (lam_c <= BAND[1])
    res = {
        "rmf": str(rmf.relative_to(REPO)), "spectra_for_quality": used,
        "channel_width_A": float(dl), "median_window_A": MEDIAN_WIN_A,
        "masked_ranges_in_band": ranges_from_bits(lam_lo[inband], lam_hi[inband], masked[inband]),
        "area_dip_ranges": ranges_from_bits(lam_lo[inband], lam_hi[inband], ((bits & 10) > 0)[inband] & ~masked[inband]),
        "dead_channel_fraction_in_band": float(((bits & 2) > 0)[inband & ~masked].mean()),
        "usable_fraction_of_band": float(1 - masked[inband].mean()),
        "n_area_dip_channels": int(((bits & 8) > 0)[inband & ~masked].sum()),
    }
    return tag, res, (lam_c, area, med, bits)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--obsid", default="0865600201")
    ap.add_argument("--orders", default="1,2")
    args = ap.parse_args()
    rgs_dir = REPO / "products" / args.obsid / "rgs"
    out = REPO / "products" / args.obsid / "phase_a" / "a3"
    out.mkdir(parents=True, exist_ok=True)

    results, traces = {}, {}
    for order in map(int, args.orders.split(",")):
        for inst in (1, 2):
            tag, res, tr = build(rgs_dir, inst, order, out)
            results[tag] = res
            traces[tag] = tr
            print(f"{tag}: usable {100 * res['usable_fraction_of_band']:.1f}% of {BAND} A; masked {res['masked_ranges_in_band']}")
            print(f"        area dips (flag): {len(res['area_dip_ranges'])} ranges, {res['n_area_dip_channels']} channels")

    # line coverage (order 1)
    cov = []
    for name, lam in LINES:
        row = {"line": name, "lambda_A": lam}
        for tag in ("rgs1_o1", "rgs2_o1") + (("rgs1_o2", "rgs2_o2") if "rgs1_o2" in traces else ()):
            lam_c, area, med, bits = traces[tag]
            win = np.abs(lam_c - lam) <= 0.1
            if not win.any() or lam < lam_c.min() or lam > lam_c.max():
                row[tag] = "no"
                continue
            b = np.bitwise_or.reduce(bits[win])
            if bits[np.argmin(np.abs(lam_c - lam))] & 5:
                row[tag] = "MASKED"
            elif b & 26:
                row[tag] = "flag:" + "+".join(s for bit, s in ((2, "deadcol"), (8, "neardead/dip"), (16, "ISM")) if b & bit)
            else:
                row[tag] = "ok"
            row[tag + "_area"] = round(float(np.median(area[win])), 2)
        cov.append(row)
    print("\nLine coverage (+-0.1 A):")
    for r in cov:
        print(f"  {r['line']:16s} {r['lambda_A']:6.2f}  " + "  ".join(f"{k}={r[k]}" for k in r if k.startswith("rgs") and not k.endswith("area")))

    with open(out / "a3_mask_summary.json", "w") as f:
        json.dump({"band_A": BAND, "low_frac": LOW_FRAC, "dip_frac": DIP_FRAC, "pad_A": PAD_A,
                   "ism_edges_A": ISM_EDGES, "gap_min_A": GAP_MIN_A, "bits": {"1": "out of band", "2": "dead channel (ignore)", "4": "gap >= gap_min_A (+pad), mask",
                                                      "8": "near dead column / area dip (flag)", "16": "ISM edge (flag)"},
                   "instruments": results, "line_coverage": cov}, f, indent=1)

    tags = [t for t in traces if t.endswith("o1")] + [t for t in traces if t.endswith("o2")]
    fig, axes = plt.subplots(len(tags), 1, figsize=(15, 3 * len(tags)), sharex=True)
    for ax, tag in zip(np.atleast_1d(axes), tags):
        lam_c, area, med, bits = traces[tag]
        o = np.argsort(lam_c)
        ax.step(lam_c[o], area[o], where="mid", color="k", lw=0.6, label="eff. area")
        ax.plot(lam_c[o], med[o], color="tab:blue", lw=0.8, label="running median")
        ymax = np.nanpercentile(area, 99.5) * 1.15
        for (lo, hi) in results[tag]["masked_ranges_in_band"]:
            ax.axvspan(lo, hi, color="tab:red", alpha=0.3, lw=0)
        for (lo, hi) in results[tag]["area_dip_ranges"]:
            ax.axvspan(lo, hi, color="tab:orange", alpha=0.5, lw=0)
        for lo, hi in ISM_EDGES.values():
            ax.axvspan(lo, hi, color="tab:purple", alpha=0.12, lw=0)
        for name, lam in LINES:
            ax.axvline(lam, color="tab:green", lw=0.6, ls=":")
            if tag == tags[0]:
                ax.text(lam, ymax, name, rotation=90, fontsize=6, va="top", ha="right", color="tab:green")
        ax.set_ylim(0, ymax)
        ax.set_xlim(5, 38)
        ax.set_ylabel(f"{tag}  cm$^2$")
        ax.axvspan(0, BAND[0], color="0.8", alpha=0.5)
        ax.axvspan(BAND[1], 40, color="0.8", alpha=0.5)
    np.atleast_1d(axes)[-1].set_xlabel("wavelength (A)   red: masked gap   orange: dead column / area dip (flag)   purple: ISM edge (flag)")
    fig.tight_layout()
    fig.savefig(out / "a3_rgs_coverage.png", dpi=140)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
