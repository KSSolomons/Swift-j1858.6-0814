#!/usr/bin/env python
"""Phase B5 (RGS): RGS fits per interval with the pn continuum AND the pn absorber frozen.

Same setup as the RGS Persistent pn-frozen fit (docs/phase_b_results.md, "Adopted strategy"):
RGS1 + RGS2 order 1, multi-sector, smoothed background, A3 masks, 7-28 A, obin, C-stat (smoothed
background), single thread. Frozen: Galactic N_H, pn bb kT, Gamma, bb/pow norm ratio, and the pn absorber
of the chosen model (covering fractions, xabs N_H / xi). Free: one overall scale (pow norm, bb tied),
the RGS2/RGS1 factor, and the local (partial-coverer) N_H.

Absorbers come from the SPEX pn fits (pn/spex/<pn interval>/absorber/<tag>/summary.json) or --absorber JSON:
  {"loc_nh": .., "loc_fcov": .., "xabs_nh": .., "xabs_xil": .., "xabs_fcov": .., "scale": ..}
Output: products/<obsid>/rgs/spex/<interval>/absorber/<tag>/ (batch, log, summary.json).
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys_path = Path(__file__).resolve().parent
import sys  # noqa: E402

sys.path.insert(0, str(sys_path))
from absorber_fit import PERSISTENT  # noqa: E402

# RGS interval name -> pn interval name
PN_NAME = {"HighFlux": "Dipping_HighFlux", "LowFlux": "Dipping_LowFlux"}


def pn_absorber(obsid, interval, tag):
    f = REPO / "products" / obsid / "pn" / "spex" / PN_NAME.get(interval, interval) / "absorber" / tag / "summary.json"
    d = json.loads(f.read_text())
    out = {k: d[k]["value"] for k in ("loc_nh", "loc_fcov", "xabs_nh", "xabs_xil", "xabs_fcov") if k in d}
    if "pow_norm" in d:
        out["scale"] = d["pow_norm"]["value"] / PERSISTENT["pow_norm"]
    return out, str(f.relative_to(REPO))


def batch(interval, ab, lam_min, lam_max, free_nh=True):
    xabs = "xabs_nh" in ab
    i_gal, i_loc = 1, 2
    i_xabs = 3 if xabs else None
    i_bb = 4 if xabs else 3
    i_pow = i_bb + 1
    chain = ",".join(str(i) for i in ([i_xabs] if xabs else []) + [i_loc, i_gal])
    ratio = PERSISTENT["bb_norm"] / PERSISTENT["pow_norm"]
    scale = ab.get("scale", 1.0)
    L = ["log out fit",
         f"data ../../../rgs1_{interval}_spex ../../../rgs1_{interval}_spex",
         f"data ../../../rgs2_{interval}_spex ../../../rgs2_{interval}_spex",
         "abun reset", "dist 13.0 kpc",
         "ign ins 1:2 0.0:1000.0 unit a", "use ins 1:2 reg 1 0.0:1000.0 unit a",
         f"ign ins 1:2 reg 1 0.0:{lam_min} unit a", f"ign ins 1:2 reg 1 {lam_max}:1000.0 unit a",
         "log exe ../../../rgs_mask_ignore_o1",
         f"obin ins 1:2 reg 1 {lam_min}:{lam_max} unit a",
         "com hot", "com hot"] + (["com xabs"] if xabs else []) + ["com bb", "com pow",
         f"com rel {i_bb} {chain}", f"com rel {i_pow} {chain}",
         "sector copy 1"]
    for sec in (1, 2):
        L += [f"par {sec} {i_gal} t v 1e-6", f"par {sec} {i_gal} t stat frozen",
              f"par {sec} {i_gal} nh v {PERSISTENT['gal_nh']}", f"par {sec} {i_gal} nh stat frozen",
              f"par {sec} {i_loc} t v 1e-6", f"par {sec} {i_loc} t stat frozen",
              f"par {sec} {i_loc} nh v {ab['loc_nh']}", f"par {sec} {i_loc} nh stat frozen",
              f"par {sec} {i_loc} nh range 0:10",
              f"par {sec} {i_loc} fcov v {ab.get('loc_fcov', 1.0)}", f"par {sec} {i_loc} fcov stat frozen"]
        if xabs:
            L += [f"par {sec} {i_xabs} nh v {ab['xabs_nh']}", f"par {sec} {i_xabs} nh stat frozen",
                  f"par {sec} {i_xabs} xil v {ab['xabs_xil']}", f"par {sec} {i_xabs} xil stat frozen",
                  f"par {sec} {i_xabs} fcov v {ab['xabs_fcov']}", f"par {sec} {i_xabs} fcov stat frozen"]
        L += [f"par {sec} {i_bb} t v {PERSISTENT['bb_t']}", f"par {sec} {i_bb} t stat frozen",
              f"par {sec} {i_pow} gamm v {PERSISTENT['pow_gamm']}", f"par {sec} {i_pow} gamm stat frozen",
              f"par {sec} {i_pow} norm v {PERSISTENT['pow_norm'] * scale}",
              f"par {sec} {i_bb} norm v {PERSISTENT['bb_norm'] * scale}"]
    # sector 2 follows sector 1; one overall scale (pow norm) with bb tied at the pn ratio
    L += [f"par 2 {i_loc} nh couple 1 {i_loc} nh",
          f"par 1 {i_pow} norm stat thawn",
          f"par 1 {i_bb} norm couple 1 {i_pow} norm factor {ratio:.6e}",
          f"par 2 {i_pow} norm couple 1 {i_pow} norm",
          f"par 2 {i_bb} norm couple 1 {i_pow} norm factor {ratio:.6e}",
          "par -2 1 norm stat thawn", "par -1 1 norm stat frozen"]
    if free_nh:
        L += [f"par 1 {i_loc} nh stat thawn"]
    L += ["fit stat cstat", "fit", "fit", "calc", "par show free", f"error 1 {i_pow} norm"]
    if free_nh:
        L += [f"error 1 {i_loc} nh"]
    # data/model dump for plots (columns: lambda, dlam+, dlam-, data, err+, err-, model, ...; one block per RGS)
    L += ["plot dev null", "plot type data", "plot ux a", "plot adum rgs_data overwrite", "quit"]
    return "\n".join(L) + "\n", i_loc, i_pow


def parse(text, i_loc, i_pow):
    out = {}
    for key, pat in [("C", r"C-statistic\s*:\s*([0-9.]+)"), ("W", r"W-statistic\s*:\s*([0-9.]+)")]:
        m = re.findall(pat, text)
        out[key] = float(m[-1]) if m else None
    m = re.findall(r"Expected C-stat\s*:\s*([0-9.]+)\s*\+/-\s*([0-9.]+)", text)
    out["C_expected"], out["C_expected_rms"] = (float(m[-1][0]), float(m[-1][1])) if m else (None, None)
    for c, p, name in [(i_loc, "nh", "loc_nh"), (i_pow, "norm", "pow_norm")]:
        m = re.findall(rf"Parameter\s+1\s+{c}\s+{p}\s*:\s*([-0-9.Ee+]+)\s+Errors:\s*([-0-9.Ee+]+)\s*,\s*([-0-9.Ee+]+)", text)
        if m:
            v, lo, hi = map(float, m[-1])
            out[name] = {"value": v, "err_lo": lo, "err_hi": hi}
    m = re.findall(r"^\s*-?2\s+1\s+norm\s+.*?([0-9.]+E[-+]\d+|[0-9]+\.[0-9]+)", text, re.M)
    if m:
        out["rgs2_over_rgs1"] = float(m[-1])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--obsid", default="0865600201")
    ap.add_argument("--interval", required=True, help="RGS interval name (Dipping, HighFlux, LowFlux, Shallow, ...)")
    ap.add_argument("--pn-tag", help="pn absorber run to freeze, e.g. M2, M1_wstat, M0_freenorm")
    ap.add_argument("--absorber", help="JSON dict instead of --pn-tag")
    ap.add_argument("--tag", default=None)
    ap.add_argument("--lam-min", type=float, default=7.0)
    ap.add_argument("--lam-max", type=float, default=28.0)
    ap.add_argument("--nh-frozen", action="store_true", help="keep the local N_H at the pn value too")
    args = ap.parse_args()
    if args.absorber:
        ab, src = json.loads(args.absorber), "command line"
    else:
        ab, src = pn_absorber(args.obsid, args.interval, args.pn_tag)
    tag = args.tag or f"pn{args.pn_tag or 'custom'}" + ("_nhfrozen" if args.nh_frozen else "")
    d = REPO / "products" / args.obsid / "rgs" / "spex" / args.interval / "absorber" / tag
    d.mkdir(parents=True, exist_ok=True)
    text, i_loc, i_pow = batch(args.interval, ab, args.lam_min, args.lam_max, not args.nh_frozen)
    (d / "fit.com").write_text(text)
    spex90 = os.environ.get("SPEX90", str(Path.home() / "miniforge3/envs/spex/opt/spex"))
    env = dict(os.environ, SPEX90=spex90, LD_LIBRARY_PATH=f"{spex90}/lib", OMP_NUM_THREADS="1", SPEX_NCORE="1",
               OMP_STACKSIZE="128M", PATH=f"{spex90}/bin:" + os.environ.get("PATH", ""))  # RGS: 1 thread (segfault)
    logf = d / "fit.out"
    if logf.exists():
        logf.unlink()
    with open(d / "fit.com") as fh:
        p = subprocess.run(["spex"], stdin=fh, cwd=d, env=env, capture_output=True, text=True, timeout=7200)
    (d / "stdout.txt").write_text(p.stdout)
    for f in d.glob("spex*.dum"):
        f.unlink()
    res = parse(p.stdout + (logf.read_text() if logf.exists() else ""), i_loc, i_pow)
    res.update({"interval": args.interval, "absorber": ab, "absorber_source": src, "returncode": p.returncode,
                "pn_loc_nh": ab["loc_nh"], "pn_scale": ab.get("scale", 1.0)})
    (d / "summary.json").write_text(json.dumps(res, indent=1))
    if res["C"] is None:
        print(f"WARNING: no C-statistic in output for {d}")
    nh, pw = res.get("loc_nh"), res.get("pow_norm")
    print(f"RGS {args.interval:9s} {tag:16s} C={res['C']}  exp {res['C_expected']} +- {res['C_expected_rms']} | "
          + (f"loc_nh={nh['value']:.4g}(-{abs(nh['err_lo']):.2g}/+{nh['err_hi']:.2g}) vs pn {ab['loc_nh']:.4g}  " if nh else "")
          + (f"scale={pw['value'] / PERSISTENT['pow_norm']:.3f} (pn {ab.get('scale', 1.0):.3f})" if pw else ""))


if __name__ == "__main__":
    main()
