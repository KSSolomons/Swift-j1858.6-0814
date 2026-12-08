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

--orders 12 adds RGS order 2 (files rgs{1,2}o2_<interval>_spex from port_to_spex.py --orders 2, mask
rgs_mask_ignore_o2.com) as further instruments after all the order-1 ones, in joint_<intervals>_o12/. Order 2 covers
~7-19 A. --dumps (after the fit) writes fast/chan.qdp and fast/trans/{abs,unabs}.qdp for fast_line_scan.Setup.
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


def instruments(intervals, orders="1"):
    """SPEX instrument order: [(file stem prefix, interval)]; order 2 after all order-1 instruments."""
    out = [(f"rgs{r}", iv) for iv in intervals for r in (1, 2)]
    if orders == "12":
        out += [(f"rgs{r}o2", iv) for iv in intervals for r in (1, 2)]
    return out


def mask_lines(obsid, n_intervals, orders="1"):
    """Re-map the A3 ignore file (written for ins 1 = RGS1, ins 2 = RGS2) to every interval's instruments."""
    out = []
    for j, o in enumerate(("1", "2") if orders == "12" else ("1",)):
        src = (REPO / "products" / obsid / "rgs" / "spex" / f"rgs_mask_ignore_o{o}.com").read_text().splitlines()
        for k in range(n_intervals):
            for ln in src:
                m = re.match(r"ign ins (\d+) (.*)", ln)
                if m:
                    out.append(f"ign ins {2 * n_intervals * j + 2 * k + int(m.group(1))} {m.group(2)}")
    return out


def batch(intervals, lam_min, lam_max, start_scales, orders="1", prefix="../../", mask="mask", binned=True,
          frozen=None, tail=None):
    """SPEX batch for the joint fit. frozen: best-fit values (summary.json) to freeze everything at, for dumps;
    tail: commands replacing the fit/error/plot block."""
    inst = instruments(intervals, orders)
    n = len(inst)
    ratio = PERSISTENT["bb_norm"] / PERSISTENT["pow_norm"]
    L = [] if frozen else ["log out fit"]
    L += [f"data {prefix}{stem}_{iv}_spex {prefix}{stem}_{iv}_spex" for stem, iv in inst]
    L += ["abun reset", "dist 13.0 kpc",
          f"ign ins 1:{n} 0.0:1000.0 unit a", f"use ins 1:{n} reg 1 0.0:1000.0 unit a",
          f"ign ins 1:{n} reg 1 0.0:{lam_min} unit a", f"ign ins 1:{n} reg 1 {lam_max}:1000.0 unit a",
          f"log exe {mask}"] + ([f"obin ins 1:{n} reg 1 {lam_min}:{lam_max} unit a"] if binned else []) + [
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
    if frozen:
        L += [f"par 1 2 nh v {frozen['loc_nh']['value']}", "par 1 2 nh stat frozen",
              f"par 1 4 norm v {frozen['pow_norm']['value']}", "par 1 4 norm stat frozen"]
        for i in range(2, n + 1):
            L += [f"par -{i} 1 norm v {frozen[f'ins{i}_norm']['value']}", f"par -{i} 1 norm stat frozen"]
        return "\n".join(L + tail) + "\n"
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


def spex_env():
    spex90 = os.environ.get("SPEX90", str(Path.home() / "miniforge3/envs/spex/opt/spex"))
    return dict(os.environ, SPEX90=spex90, LD_LIBRARY_PATH=f"{spex90}/lib", OMP_NUM_THREADS="1", SPEX_NCORE="1",
                OMP_STACKSIZE="128M", PATH=f"{spex90}/bin:" + os.environ.get("PATH", ""))


def run(text, cwd):
    cwd.mkdir(parents=True, exist_ok=True)
    (cwd / "run.com").write_text(text)
    p = subprocess.run(["spex"], input=text, cwd=cwd, env=spex_env(), capture_output=True, text=True, timeout=10800)
    (cwd / "stdout.txt").write_text(p.stdout)
    for f in cwd.glob("spex*.dum"):
        f.unlink()
    return p.stdout


def dumps(jdir, intervals, lam_min, lam_max, orders):
    """Per-channel model dump (no obin) and absorber transmission, frozen at the baseline fit (as fast/chan_dump.com
    and fast/trans/t.com of joint_Persistent_Shallow)."""
    summ = json.loads((jdir / "baseline" / "summary.json").read_text())
    # instrument normalisations as fast_line_scan.Setup reads them (summary.json may lack them)
    for i, v in re.findall(r"Instrument\s+(\d+) region\s+1 has norm\s+([-0-9.E+]+)",
                           (jdir / "baseline" / "stdout.txt").read_text()):
        summ.setdefault(f"ins{int(i)}_norm", {"value": float(v)})
    fast = jdir / "fast"
    out = run(batch(intervals, lam_min, lam_max, {}, orders, prefix="../../../", mask="../../baseline/mask",
                    binned=False, frozen=summ, tail=["fit stat cstat", "calc", "plot dev null", "plot type data",
                                                     "plot ux a", "plot adum chan overwrite", "quit"]), fast / "chan_run")
    (fast / "chan_run" / "chan.qdp").replace(fast / "chan.qdp")
    print("chan dump C (unbinned):", re.findall(r"C-statistic\s*:\s*([0-9.]+)", out)[-1:])
    zero = [f"par {s} {c} nh v 0" for s in (1, 2) for c in (1, 2)]
    run(batch(intervals, lam_min, lam_max, {}, orders, prefix="../../../", mask="../../baseline/mask",
              frozen=summ, tail=["fit stat cstat", "calc", "plot dev null", "plot type model", "plot ux kev",
                                 "plot adum abs overwrite"] + zero + ["calc", "plot adum unabs overwrite", "quit"]),
        fast / "trans")
    print("trans dumps:", sorted(f.name for f in (fast / "trans").glob("*.qdp")))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--obsid", default="0865600201")
    ap.add_argument("--intervals", default="Persistent,Shallow")
    ap.add_argument("--tag", default="baseline")
    ap.add_argument("--lam-min", type=float, default=7.0)
    ap.add_argument("--lam-max", type=float, default=28.0)
    ap.add_argument("--orders", choices=["1", "12"], default="1", help="12: add RGS order 2 (own workspace)")
    ap.add_argument("--dumps", action="store_true", help="write the fast-code dumps from the baseline fit and stop")
    args = ap.parse_args()
    intervals = args.intervals.split(",")
    jdir = REPO / "products" / args.obsid / "rgs" / "spex" / (f"joint_{'_'.join(intervals)}"
                                                             + ("_o12" if args.orders == "12" else ""))
    if args.dumps:
        dumps(jdir, intervals, args.lam_min, args.lam_max, args.orders)
        return
    inst = instruments(intervals, args.orders)
    n = len(inst)
    d = jdir / args.tag
    d.mkdir(parents=True, exist_ok=True)
    (d / "mask.com").write_text("\n".join(mask_lines(args.obsid, len(intervals), args.orders)) + "\n")
    # start: Shallow ~4% above Persistent (pn); RGS2/RGS1 ~0.99 (same for order 2)
    start = {}
    for i, (stem, iv) in enumerate(inst, start=1):
        s = (1.04 if iv == "Shallow" else 1.0) * (0.99 if stem.startswith("rgs2") else 1.0)
        if i > 1:
            start[i] = s
    (d / "fit.com").write_text(batch(intervals, args.lam_min, args.lam_max, start, args.orders))
    with open(d / "fit.com") as fh:
        p = subprocess.run(["spex"], stdin=fh, cwd=d, env=spex_env(), capture_output=True, text=True, timeout=10800)
    (d / "stdout.txt").write_text(p.stdout)
    for f in d.glob("spex*.dum"):
        f.unlink()
    res = parse(p.stdout, n)
    res.update({"intervals": intervals, "orders": args.orders,
                "instrument_map": {f"ins{i}": f"{stem.upper()} {iv}" for i, (stem, iv) in enumerate(inst, start=1)},
                "returncode": p.returncode})
    (d / "summary.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
