#!/usr/bin/env python
"""Phase B5: absorber-only fits of pn intervals with the continuum frozen to Persistent (Caruso et al. 2026).

Dips are absorption events, so the intrinsic continuum (shape AND normalisation) is taken from the pn
Persistent fit and frozen; only absorbers vary:
  M0: hot_gal(frozen) x hot_loc(nh free, full cover)            x (bb + pow)
  M1: hot_gal(frozen) x hot_loc(nh, fcov free)                  x (bb + pow)   neutral partial covering
  M2: hot_gal(frozen) x hot_loc(nh, fcov free) x xabs(nh, xil, fcov free) x (bb + pow)
Optionally --free-norm lets one overall continuum scale float (bb tied to pow at the Persistent ratio).

Writes products/<obsid>/pn/spex/<interval>/absorber/<model>/ (batch file, SPEX log, summary JSON) and prints
C, expected C and the free parameters with 1-sigma errors.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]

# pn Persistent best fit (docs/phase_b_results.md)
PERSISTENT = {"gal_nh": 1.83e-3, "loc_nh": 5.9478e-4, "bb_t": 0.64939, "bb_norm": 8.31252e-9,
              "pow_gamm": 1.5242, "pow_norm": 0.98734}


def batch(interval, model, emin, emax, start, free_norm, stat="cstat"):
    xabs = model == "M2"
    i_gal, i_loc = 1, 2
    i_xabs = 3 if xabs else None
    i_bb = 4 if xabs else 3
    i_pow = i_bb + 1
    chain = ",".join(str(i) for i in ([i_xabs] if xabs else []) + [i_loc, i_gal])
    L = [f"log out fit_{model}",
         f"data ../../../pn_{interval}_spex ../../../pn_{interval}_spex",
         "abun reset", "dist 13.0 kpc",
         f"ign 0.0:{emin} unit kev", f"ign {emax}:100.0 unit kev", f"obin ins 1 reg 1 {emin}:{emax} unit kev",
         "com hot", "com hot"] + (["com xabs"] if xabs else []) + ["com bb", "com pow",
         f"com rel {i_bb} {chain}", f"com rel {i_pow} {chain}",
         f"par 1 {i_gal} t v 1e-6", f"par 1 {i_gal} t stat frozen", f"par 1 {i_gal} nh v {PERSISTENT['gal_nh']}", f"par 1 {i_gal} nh stat frozen",
         f"par 1 {i_loc} t v 1e-6", f"par 1 {i_loc} t stat frozen", f"par 1 {i_loc} nh v {start.get('loc_nh', 3e-3)}", f"par 1 {i_loc} nh stat thawn",
         f"par 1 {i_loc} nh range 0:10"]
    if model in ("M1", "M2"):
        L += [f"par 1 {i_loc} fcov v {start.get('loc_fcov', 0.7)}", f"par 1 {i_loc} fcov stat thawn",
              f"par 1 {i_loc} fcov range 0:1"]
    if xabs:
        L += [f"par 1 {i_xabs} nh v {start.get('xabs_nh', 1e-2)}", f"par 1 {i_xabs} nh stat thawn",
              f"par 1 {i_xabs} nh range 0:10",
              f"par 1 {i_xabs} xil v {start.get('xabs_xil', 2.5)}", f"par 1 {i_xabs} xil stat thawn",
              f"par 1 {i_xabs} xil range -2:5",
              f"par 1 {i_xabs} fcov v {start.get('xabs_fcov', 0.8)}", f"par 1 {i_xabs} fcov stat thawn",
              f"par 1 {i_xabs} fcov range 0:1"]
    L += [f"par 1 {i_bb} t v {PERSISTENT['bb_t']}", f"par 1 {i_bb} t stat frozen",
          f"par 1 {i_bb} norm v {PERSISTENT['bb_norm']}", f"par 1 {i_bb} norm stat frozen",
          f"par 1 {i_pow} gamm v {PERSISTENT['pow_gamm']}", f"par 1 {i_pow} gamm stat frozen",
          f"par 1 {i_pow} norm v {PERSISTENT['pow_norm']}", f"par 1 {i_pow} norm stat frozen"]
    if free_norm:
        L += [f"par 1 {i_pow} norm stat thawn",
              f"par 1 {i_bb} norm couple 1 {i_pow} norm factor {PERSISTENT['bb_norm'] / PERSISTENT['pow_norm']:.6e}"]
    L += [f"fit stat {stat}", "fit", "fit", "fit", "calc", "par show free", "error dchi 1"]
    free = [(i_loc, "nh")] + ([(i_loc, "fcov")] if model in ("M1", "M2") else []) + \
           ([(i_xabs, "nh"), (i_xabs, "xil"), (i_xabs, "fcov")] if xabs else []) + ([(i_pow, "norm")] if free_norm else [])
    L += [f"error 1 {c} {p}" for c, p in free]
    L += ["quit"]
    names = {i_loc: "loc", i_xabs: "xabs", i_pow: "pow"}
    return "\n".join(L) + "\n", [(c, p, f"{names[c]}_{p}") for c, p in free]


def parse(log_text, free):
    out = {}
    m = re.findall(r"C-statistic\s*:\s*([0-9.]+)", log_text)
    out["C"] = float(m[-1]) if m else None
    m = re.findall(r"W-statistic\s*:\s*([0-9.]+)", log_text)
    out["W"] = float(m[-1]) if m else None
    m = re.findall(r"Expected C-stat\s*:\s*([0-9.]+)\s*\+/-\s*([0-9.]+)", log_text)
    out["C_expected"], out["C_expected_rms"] = (float(m[-1][0]), float(m[-1][1])) if m else (None, None)
    for c, p, name in free:
        m = re.findall(rf"Parameter\s+1\s+{c}\s+{p}\s*:\s*([-0-9.Ee+]+)\s+Errors:\s*([-0-9.Ee+]+)\s*,\s*([-0-9.Ee+]+)", log_text)
        if m:
            v, lo, hi = map(float, m[-1])
            out[name] = {"value": v, "err_lo": lo, "err_hi": hi}
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--obsid", default="0865600201")
    ap.add_argument("--interval", required=True)
    ap.add_argument("--models", default="M0,M1,M2")
    ap.add_argument("--emin", type=float, default=0.7)
    ap.add_argument("--emax", type=float, default=8.0)
    ap.add_argument("--free-norm", action="store_true")
    ap.add_argument("--stat", default="cstat", choices=["cstat", "wstat"],
                    help="statistic to minimise; wstat accounts for background noise (pn timing bkg is scaled ~7x)")
    ap.add_argument("--start", default="{}", help="JSON dict of start values (loc_nh, loc_fcov, xabs_nh, xabs_xil, xabs_fcov)")
    args = ap.parse_args()
    start = json.loads(args.start)
    base = REPO / "products" / args.obsid / "pn" / "spex" / args.interval / "absorber"
    spex90 = os.environ.get("SPEX90", str(Path.home() / "miniforge3/envs/spex/opt/spex"))
    env = dict(os.environ, SPEX90=spex90, LD_LIBRARY_PATH=f"{spex90}/lib", OMP_NUM_THREADS="4", SPEX_NCORE="4",
               OMP_STACKSIZE="128M", PATH=f"{spex90}/bin:" + os.environ.get("PATH", ""))
    results = {}
    for model in args.models.split(","):
        tag = model + ("_freenorm" if args.free_norm else "") + ("_wstat" if args.stat != "cstat" else "")
        d = base / tag            # pn/spex/<interval>/absorber/<tag>: 3 levels below pn/spex/, matching ../../../
        d.mkdir(parents=True, exist_ok=True)
        text, free = batch(args.interval, model, args.emin, args.emax, start, args.free_norm, args.stat)
        (d / "fit.com").write_text(text)
        logf = d / f"fit_{model}.out"
        if logf.exists():
            logf.unlink()
        with open(d / "fit.com") as fh:
            p = subprocess.run(["spex"], stdin=fh, cwd=d, env=env, capture_output=True, text=True, timeout=3600)
        for f in d.glob("spex*.dum"):
            f.unlink()
        res = parse(logf.read_text() if logf.exists() else "", free)
        res["returncode"] = p.returncode
        res.update({"interval": args.interval, "model": model, "free_norm": args.free_norm,
                    "emin": args.emin, "emax": args.emax})
        if res["C"] is None:
            print(f"WARNING: no C-statistic in {logf} -- data probably not loaded; check the batch/paths")
        (d / "summary.json").write_text(json.dumps(res, indent=1))
        results[tag] = res
        pars = "  ".join(f"{k}={v['value']:.4g}(-{abs(v['err_lo']):.2g}/+{v['err_hi']:.2g})"
                         for k, v in res.items() if isinstance(v, dict))
        print(f"{args.interval:17s} {tag:12s} C={res['C']}  W={res['W']}  exp {res['C_expected']} +- {res['C_expected_rms']}  rc={p.returncode} | {pars}")
    return results


if __name__ == "__main__":
    main()
