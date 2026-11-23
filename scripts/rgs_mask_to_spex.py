#!/usr/bin/env python
"""Turn the A3 RGS masks into SPEX `ignore` commands.

Reads products/<obsid>/phase_a/a3/rgs{1,2}_o{n}_mask.csv (from scripts/phase_a/a3_rgs_mask.py) and
writes products/<obsid>/rgs/spex/rgs_mask_ignore_o<orders>.com with one line per contiguous range of
masked channels (bits 1|2|4: out of band, dead channel / hot-pixel spike, gap):
    ign ins <i> reg <r> <lo>:<hi> unit a
Instrument numbering follows the multi-sector SPEX files (RGS1 -> ins 1, RGS2 -> ins 2). With more than
one order per file, regions are numbered order-by-order as in port_to_spex.py.
Flag bits (8 near-dead/area dip, 16 ISM edge) are NOT ignored; they matter only for line candidates.
The workflow executes this file (`log exe`) BEFORE `obin`, so optimal bins never straddle masked channels.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
MASK_BITS = 1 | 2 | 4


def ranges(lo, hi, masked):
    o = np.argsort(lo)
    lo, hi, m = lo[o], hi[o], masked[o]
    out, start, end = [], None, None
    for a, b, flag in zip(lo, hi, m):
        if flag:
            if start is None:
                start = a
            end = b
        elif start is not None:
            out.append((start, end))
            start = None
    if start is not None:
        out.append((start, end))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--obsid", default="0865600201")
    ap.add_argument("--orders", default="1")
    args = ap.parse_args()
    orders = [int(o) for o in args.orders.split(",")]
    a3 = REPO / "products" / args.obsid / "phase_a" / "a3"
    out = REPO / "products" / args.obsid / "rgs" / "spex" / f"rgs_mask_ignore_o{''.join(map(str, orders))}.com"
    lines = [f"# RGS channel masks from phase_a/a3 (bits {MASK_BITS}); written by scripts/rgs_mask_to_spex.py"]
    for inst in (1, 2):
        for k, order in enumerate(orders):
            reg = k + 1
            d = np.genfromtxt(a3 / f"rgs{inst}_o{order}_mask.csv", delimiter=",", names=True)
            masked = (d["bits"].astype(int) & MASK_BITS) > 0
            rr = ranges(d["lambda_lo_A"], d["lambda_hi_A"], masked)
            # keep only ranges that touch 5-40 A (outside that the workflow ignores everything anyway)
            rr = [(a, b) for a, b in rr if b > 5 and a < 40]
            lines.append(f"# RGS{inst} order {order}: {len(rr)} ranges, {np.sum([b - a for a, b in rr]):.2f} A")
            lines += [f"ign ins {inst} reg {reg} {a:.4f}:{b:.4f} unit a" for a, b in rr]
            print(f"RGS{inst} o{order}: {len(rr)} ignore ranges ({np.sum([b - a for a, b in rr]):.2f} A)")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines) + "\n")
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
