#!/usr/bin/env python
"""Phase C2: blind Gaussian line scan on the joint RGS baseline (scripts/spex_cli/rgs_joint_fit.py).

Plan §4 C1-C3: 0.02 A grid over 7-28 A; line widths unresolved (100 km/s), 1000 and 3000 km/s (FWHM = lambda v/c);
continuum and all normalisations frozen at the joint baseline; only the Gaussian normalisation is fitted, and it may
be NEGATIVE (absorption). Records C, Delta C = C_base - C and the signed normalisation at every grid point.

Multi-sector care (plan §6 bug): the Gaussian is created BEFORE `sector copy 1` and its sector-2 copy is coupled to
sector 1 with the negative range set in BOTH sectors (sector 2 otherwise keeps the default lower limit 0).

Mask edges are not skipped (the two RGS have different masks; skipping every edge would drop ~14 A). Instead each
grid point is flagged `near_mask_edge` when it lies within --edge-tol A of an edge of a masked range in any instrument,
and `covered_by` lists which RGS cover it. Candidates with the flag set need the C6 checks before anything else.

Runs --nproc single-threaded SPEX processes in parallel (RGS segfaults with OpenMP threads).
Output: products/<obsid>/rgs/spex/joint_<intervals>/scan/scan_<width>kms.csv and scan.png.
Local significance sqrt(Delta C) is NOT the detection significance (plan C3/C4: global significance needs simulations).
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import json
import os
import re
import subprocess
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
C_KMS = 299792.458


def header(base_dir: Path):
    """Baseline batch up to the fit, with the Gaussian added, all baseline parameters frozen at their best values."""
    fit = (base_dir / "fit.com").read_text().splitlines()
    summ = json.loads((base_dir / "summary.json").read_text())
    stdout = (base_dir / "stdout.txt").read_text()
    ins = {int(i): float(v) for i, v in re.findall(r"Instrument\s+(\d+) region\s+1 has norm\s+([-0-9.E+]+)", stdout)}
    out = []
    for ln in fit:
        if ln.startswith("fit stat"):
            break
        if ln == "log out fit":
            continue
        if ln == "sector copy 1":
            out += ["com gaus", "com rel 5 2,1"]
        if ln.startswith("data "):
            ln = ln.replace("../../", "../../../")  # chunk dirs are joint_*/scan/chunk_*: one level deeper
        if ln == "log exe mask":
            ln = "log exe ../../baseline/mask"
        out.append(ln)
    out += [f"par 1 2 nh v {summ['loc_nh']['value']}", "par 1 2 nh stat frozen",
            f"par 1 4 norm v {summ['pow_norm']['value']}", "par 1 4 norm stat frozen"]
    for i, v in sorted(ins.items()):
        if i > 1:
            out += [f"par -{i} 1 norm v {v}", f"par -{i} 1 norm stat frozen"]
    for sec in (1, 2):
        out += [f"par {sec} 5 type v 1", f"par {sec} 5 norm range -1e10:1e10", f"par {sec} 5 norm v 0"]
    out += ["par 2 5 norm couple 1 5 norm", "par 2 5 w couple 1 5 w", "par 2 5 awid couple 1 5 awid",
            "par 1 5 norm stat frozen", "fit stat cstat", "calc", "fit", "par 1 5 norm stat thawn"]
    return out


def run_chunk(args):
    hdr, pts, vkms, wdir, k = args
    L = list(hdr)
    for lam in pts:
        L += [f"par 1 5 w v {lam:.4f}", f"par 1 5 awid v {lam * vkms / C_KMS:.5f}", "par 1 5 norm v 0", "fit"]
    L += ["quit"]
    spex90 = os.environ.get("SPEX90", str(Path.home() / "miniforge3/envs/spex/opt/spex"))
    env = dict(os.environ, SPEX90=spex90, LD_LIBRARY_PATH=f"{spex90}/lib", OMP_NUM_THREADS="1", SPEX_NCORE="1",
               OMP_STACKSIZE="128M", PATH=f"{spex90}/bin:" + os.environ.get("PATH", ""))
    cdir = wdir / f"chunk_{vkms}_{k:02d}"
    cdir.mkdir(parents=True, exist_ok=True)
    p = subprocess.run(["spex"], input="\n".join(L) + "\n", cwd=cdir, env=env, capture_output=True, text=True,
                       timeout=7200)
    for f in cdir.glob("spex*.dum"):
        f.unlink()
    return parse(p.stdout), p.returncode, cdir


def parse(text):
    """Walk the output: each fit prints the parameter table (w, norm) then the statistic block."""
    w = norm = None
    base = None
    rows = {}
    for ln in text.splitlines():
        m = re.match(r"\s*1\s+5 gaus w\s+Wavelength \(Ang\)\s+([-0-9.E+]+)", ln)
        if m:
            w = round(float(m.group(1)), 4)
            continue
        m = re.match(r"\s*1\s+5 gaus norm Norm \(1E44 ph/s\)\s+([-0-9.E+]+)", ln)
        if m:
            norm = float(m.group(1))
            continue
        m = re.match(r"\s*C-statistic\s*:\s*([0-9.]+)", ln)
        if m:
            c = float(m.group(1))
            if base is None:
                base = c
            elif w is not None:
                rows[w] = (c, norm)
    return base, rows


def edges_from_mask(mask_file: Path, n_ins: int):
    """Mask-range edges per instrument parity (odd ins = RGS1, even = RGS2), plus coverage helpers."""
    rng = {1: [], 2: []}
    for ln in mask_file.read_text().splitlines():
        m = re.match(r"ign ins (\d+) reg 1 ([0-9.]+):([0-9.]+) unit a", ln)
        if m:
            inst = 1 if int(m.group(1)) % 2 == 1 else 2
            rng[inst].append((float(m.group(2)), float(m.group(3))))
    return {k: sorted(set(v)) for k, v in rng.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--obsid", default="0865600201")
    ap.add_argument("--joint", default="joint_Persistent_Shallow")
    ap.add_argument("--widths", default="100,1000,3000", help="line FWHM in km/s")
    ap.add_argument("--lam-min", type=float, default=7.0)
    ap.add_argument("--lam-max", type=float, default=28.0)
    ap.add_argument("--step", type=float, default=0.02)
    ap.add_argument("--nproc", type=int, default=12)
    ap.add_argument("--edge-tol", type=float, default=0.05)
    args = ap.parse_args()
    jdir = REPO / "products" / args.obsid / "rgs" / "spex" / args.joint
    wdir = jdir / "scan"
    wdir.mkdir(parents=True, exist_ok=True)
    hdr = header(jdir / "baseline")
    (wdir / "header.com").write_text("\n".join(hdr) + "\n")
    grid = np.round(np.arange(args.lam_min + args.step, args.lam_max - args.step / 2, args.step), 4)
    masks = edges_from_mask(jdir / "baseline" / "mask.com", 4)

    def masked(inst, lam):
        return any(a <= lam <= b for a, b in masks[inst])

    def near_edge(lam):
        return any(min(abs(lam - a), abs(lam - b)) <= args.edge_tol for inst in (1, 2) for a, b in masks[inst])

    jobs = []
    for v in [int(x) for x in args.widths.split(",")]:
        for k, pts in enumerate(np.array_split(grid, args.nproc)):
            jobs.append((hdr, list(pts), v, wdir, k))
    results = {}
    with cf.ThreadPoolExecutor(max_workers=args.nproc) as ex:
        for (base, rows), rc, cdir in ex.map(run_chunk, jobs):
            v = int(cdir.name.split("_")[1])
            results.setdefault(v, {"base": [], "rows": {}})
            results[v]["base"].append(base)
            results[v]["rows"].update(rows)
            if rc != 0 or not rows:
                print(f"WARNING: {cdir} rc={rc}, {len(rows)} points")
    summary = {}
    for v, r in sorted(results.items()):
        base = float(np.median([b for b in r["base"] if b is not None]))
        out = wdir / f"scan_{v}kms.csv"
        with open(out, "w", newline="") as fh:
            wr = csv.writer(fh)
            wr.writerow(["lambda_A", "C", "dC", "norm", "sign", "local_sigma", "covered_by", "near_mask_edge"])
            for lam in grid:
                key = round(float(lam), 4)
                if key not in r["rows"]:
                    continue
                c, nrm = r["rows"][key]
                dc = base - c
                cov = "+".join(f"RGS{i}" for i in (1, 2) if not masked(i, lam)) or "none"
                wr.writerow([f"{lam:.3f}", f"{c:.3f}", f"{dc:.3f}", f"{nrm:.5e}", "em" if nrm > 0 else "abs",
                             f"{np.sqrt(max(dc, 0)):.2f}", cov, int(near_edge(lam))])
        d = np.genfromtxt(out, delimiter=",", names=True, dtype=None, encoding=None)
        top = np.argsort(-d["dC"])[:8]
        summary[v] = {"C_base": base, "n_points": int(len(d)),
                      "top": [{k: (d[k][i].item() if hasattr(d[k][i], "item") else d[k][i])
                               for k in ("lambda_A", "dC", "sign", "covered_by", "near_mask_edge")} for i in top]}
        print(f"\nwidth {v} km/s: C_base {base:.2f}, {len(d)} points; top Delta C:")
        for t in summary[v]["top"]:
            print(f"   {t['lambda_A']:7.3f} A  dC {t['dC']:6.2f}  {t['sign']:3s}  {t['covered_by']:9s}"
                  f"{'  NEAR MASK EDGE' if t['near_mask_edge'] else ''}")
    (wdir / "scan_summary.json").write_text(json.dumps(summary, indent=1, default=str))


if __name__ == "__main__":
    main()
