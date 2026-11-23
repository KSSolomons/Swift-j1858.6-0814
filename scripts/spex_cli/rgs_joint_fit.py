#!/usr/bin/env python
"""Phase C baseline: joint RGS fit of several intervals (default Persistent + Shallow) with one shared model.

Each interval contributes its RGS1 and RGS2 order-1 SPEX files as separate instruments:
    interval k (0-based) -> RGS1 = ins 2k+1, RGS2 = ins 2k+2
The files carry their own model sectors (RGS1 -> sector 1, RGS2 -> sector 2), so all intervals share the model;
sector 2 is coupled to sector 1. Model: pn continuum (bb kT, Gamma, bb/pow ratio frozen to pn Persistent),
local N_H free and shared, overall level (pow norm) free. Every instrument except ins 1 has a free normalisation:
this gives RGS2/RGS1 and a separate scale for each additional interval (Shallow is ~4% brighter and drifts),
so the intervals are combined without being merged. Any line added later to the model appears in all intervals;
check candidates in each interval separately as well.

Same settings as the single-interval RGS fits: smoothed background, A3 masks (re-mapped to every instrument),
7-28 A, obin, C-stat, one thread. Writes products/<obsid>/rgs/spex/joint_<intervals>/<tag>/ with the batch file,
log, summary.json and a `plot adum` data/model dump.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from absorber_fit import PERSISTENT  # noqa: E402


def mask_lines(obsid, n_intervals):
    """Re-map the A3 ignore file (written for ins 1 = RGS1, ins 2 = RGS2) to every interval's instruments."""
    src = (REPO / "products" / obsid / "rgs" / "spex" / "rgs_mask_ignore_o1.com").read_text().splitlines()
    out = []
    for k in range(n_intervals):
        for ln in src:
            m = re.match(r"ign ins (\d+) (.*)", ln)
            if m:
                out.append(f"ign ins {2 * k + int(m.group(1))} {m.group(2)}")
    return out


def batch(intervals, lam_min, lam_max, start_scales):
    n = 2 * len(intervals)
    ratio = PERSISTENT["bb_norm"] / PERSISTENT["pow_norm"]
    L = ["log out fit"]
    for iv in intervals:
        L += [f"data ../../rgs1_{iv}_spex ../../rgs1_{iv}_spex", f"data ../../rgs2_{iv}_spex ../../rgs2_{iv}_spex"]
    L += ["abun reset", "dist 13.0 kpc",
          f"ign ins 1:{n} 0.0:1000.0 unit a", f"use ins 1:{n} reg 1 0.0:1000.0 unit a",
          f"ign ins 1:{n} reg 1 0.0:{lam_min} unit a", f"ign ins 1:{n} reg 1 {lam_max}:1000.0 unit a",
          "log exe mask", f"obin ins 1:{n} reg 1 {lam_min}:{lam_max} unit a",
          "com hot", "com hot", "com bb", "com pow", "com rel 3 2,1", "com rel 4 2,1", "sector copy 1"]
    for sec in (1, 2):
        L += [f"par {sec} 1 t v 1e-6", f"par {sec} 1 t stat frozen",
              f"par {sec} 1 nh v {PERSISTENT['gal_nh']}", f"par {sec} 1 nh stat frozen",
              f"par {sec} 2 t v 1e-6", f"par {sec} 2 t stat frozen",
              f"par {sec} 2 nh v {PERSISTENT['loc_nh']}", f"par {sec} 2 nh range 0:1",
              f"par {sec} 3 t v {PERSISTENT['bb_t']}", f"par {sec} 3 t stat frozen",
              f"par {sec} 4 gamm v {PERSISTENT['pow_gamm']}", f"par {sec} 4 gamm stat frozen",
              f"par {sec} 4 norm v {PERSISTENT['pow_norm']}", f"par {sec} 3 norm v {PERSISTENT['bb_norm']}"]
    L += ["par 2 2 nh couple 1 2 nh",
          "par 1 2 nh stat thawn", "par 1 4 norm stat thawn",
          f"par 1 3 norm couple 1 4 norm factor {ratio:.6e}",
          "par 2 4 norm couple 1 4 norm",
          f"par 2 3 norm couple 1 4 norm factor {ratio:.6e}",
          "par -1 1 norm stat frozen"]
    for i in range(2, n + 1):
        L += [f"par -{i} 1 norm v {start_scales.get(i, 1.0)}", f"par -{i} 1 norm stat thawn"]
    L += ["fit stat cstat", "fit", "fit", "calc", "par show free",
          "error 1 2 nh", "error 1 4 norm"] + [f"error -{i} 1 norm" for i in range(2, n + 1)]
    L += ["plot dev null", "plot type data", "plot ux a", "plot adum rgs_data overwrite", "quit"]
    return "\n".join(L) + "\n"


def parse(text, n):
    out = {}
    for key, pat in [("C", r"C-statistic\s*:\s*([0-9.]+)")]:
        m = re.findall(pat, text)
        out[key] = float(m[-1]) if m else None
    m = re.findall(r"Expected C-stat\s*:\s*([0-9.]+)\s*\+/-\s*([0-9.]+)", text)
    out["C_expected"], out["C_expected_rms"] = (float(m[-1][0]), float(m[-1][1])) if m else (None, None)
    for sec_comp, name in [(r"1\s+2\s+nh", "loc_nh"), (r"1\s+4\s+norm", "pow_norm")] + \
            [(rf"-{i}\s+1\s+norm", f"ins{i}_norm") for i in range(2, n + 1)]:
        m = re.findall(rf"Parameter\s+{sec_comp}\s*:\s*([-0-9.Ee+]+)\s+Errors:\s*([-0-9.Ee+]+)\s*,\s*([-0-9.Ee+]+)", text)
        if m:
            v, lo, hi = map(float, m[-1])
            out[name] = {"value": v, "err_lo": lo, "err_hi": hi}
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--obsid", default="0865600201")
    ap.add_argument("--intervals", default="Persistent,Shallow")
    ap.add_argument("--tag", default="baseline")
    ap.add_argument("--lam-min", type=float, default=7.0)
    ap.add_argument("--lam-max", type=float, default=28.0)
    args = ap.parse_args()
    intervals = args.intervals.split(",")
    n = 2 * len(intervals)
    d = REPO / "products" / args.obsid / "rgs" / "spex" / f"joint_{'_'.join(intervals)}" / args.tag
    d.mkdir(parents=True, exist_ok=True)
    (d / "mask.com").write_text("\n".join(mask_lines(args.obsid, len(intervals))) + "\n")
    # start: Shallow ~4% above Persistent (pn); RGS2/RGS1 ~0.99
    start = {2: 0.99}
    for k in range(1, len(intervals)):
        s = 1.04 if intervals[k] == "Shallow" else 1.0
        start[2 * k + 1], start[2 * k + 2] = s, s * 0.99
    (d / "fit.com").write_text(batch(intervals, args.lam_min, args.lam_max, start))
    spex90 = os.environ.get("SPEX90", str(Path.home() / "miniforge3/envs/spex/opt/spex"))
    env = dict(os.environ, SPEX90=spex90, LD_LIBRARY_PATH=f"{spex90}/lib", OMP_NUM_THREADS="1", SPEX_NCORE="1",
               OMP_STACKSIZE="128M", PATH=f"{spex90}/bin:" + os.environ.get("PATH", ""))
    with open(d / "fit.com") as fh:
        p = subprocess.run(["spex"], stdin=fh, cwd=d, env=env, capture_output=True, text=True, timeout=10800)
    (d / "stdout.txt").write_text(p.stdout)
    for f in d.glob("spex*.dum"):
        f.unlink()
    res = parse(p.stdout, n)
    res.update({"intervals": intervals, "instrument_map": {f"ins{2 * k + 1}": f"RGS1 {iv}" for k, iv in enumerate(intervals)}
                | {f"ins{2 * k + 2}": f"RGS2 {iv}" for k, iv in enumerate(intervals)}, "returncode": p.returncode})
    (d / "summary.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
