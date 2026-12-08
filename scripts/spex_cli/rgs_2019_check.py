#!/usr/bin/env python
"""Line-recovery check: the 2019 RGS observations (Buisson et al. 2020, MNRAS 498, 68) through the 2020 pipeline.

Buisson et al. found N VII, O VII and O VIII emission in the combined RGS spectrum of ObsIDs 0831791201 (58 ks) and
0831791701 (45 ks), with posterior P(strength > 0) = 0.9997 / 0.994 / 0.989 (no look-elsewhere correction). If the
2020 method is sound, it should find the same lines at the same fluxes on the same data, and the simulations tell
what those lines are worth after the look-elsewhere correction. That calibrates the 2020 non-detections.

Same as 2020: whole-observation rgsproc spectra (bkgcorrect=no, xpsfexcl=99; scripts/03b with RGS_INTERVALS=Full),
smoothed local background, A3 channel masks (each observation its own), RGS1+2 order 1, 7-28 A, obin, C-stat,
one thread; fast numpy scan validated against SPEX; Poisson simulations for the global significance.
Different from 2020 (there is no pn continuum prior here): continuum fitted in RGS alone, as Buisson et al. did:
Galactic hot (HI4PI 1.83e21, frozen) x local hot (N_H free) x bb (kT, norm free); one model shared by both
observations, a free normalisation for every spectrum but the first (RGS2/RGS1 and the 701/201 flux ratio).
No flare filtering (Buisson et al. used none; the background shows one small RGS2 flare, ~3% of 201).
Different from Buisson et al.: order 1 by default (they also used order 2; --orders 12 adds it, in its own workspace
joint_O1201_O1701_o12), smoothed background, obin binning, masks.

Workspace: products/2019_joint/rgs/spex/ (spectra rgs{1,2}_O{1201,1701}_spex) and joint_O1201_O1701/.

Modes (in order):
  stage      copy the SPEX files, write the combined mask (each observation's own A3 mask)
  fit        SPEX baseline fit [--pow adds a power law, to test whether it is needed]
  dumps      SPEX per-channel model dump (chan.qdp) and absorber transmission (trans/) for the fast code
  validate   SPEX scan at a few wavelengths vs the fast code (Delta C must agree)
  scan       fast scan, 7-28 A, widths 100/1000/3000 km/s
  simulate   noise-only simulations (as fast_line_scan.py simulate)
  significance  global p of the real peaks
  lines      Buisson's lines: fluxes, 90% intervals, local Delta C, global p in the blind scan, 2020 comparison
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import norm as normal

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fast_line_scan as F  # noqa: E402

REPO = F.REPO
OBS = [("0831791201", "O1201"), ("0831791701", "O1701")]
INST_O1 = [("rgs1", "O1201"), ("rgs2", "O1201"), ("rgs1", "O1701"), ("rgs2", "O1701")]
INST = INST_O1
WS = "2019_joint"
SPEX_DIR = REPO / "products" / WS / "rgs" / "spex"
J = SPEX_DIR / "joint_O1201_O1701"


def configure(orders):
    """--orders 12: append RGS order 2 (spectra rgs{1,2}o2_O*_spex, after the four order-1 spectra) and work in
    joint_O1201_O1701_o12. Order 2 covers ~7-19 A only (O VIII, Ne, Mg, Fe XVII; not O VII or N VII)."""
    global INST, J
    if orders == "12":
        INST = INST_O1 + [(r + "o2", t) for r, t in INST_O1]
        J = SPEX_DIR / "joint_O1201_O1701_o12"
    else:
        INST, J = INST_O1, SPEX_DIR / "joint_O1201_O1701"
GAL_NH = 0.00183          # 1e28 m^-2 = 1.83e21 cm^-2 (HI4PI), as 2020
LAM_MIN, LAM_MAX = 7.0, 28.0
WIDTHS = (100, 1000, 3000)
C_KMS = F.C_KMS
DCHI = 2.706
# Buisson et al. 2020 Table 1 (combined; 1e-6 ph cm^-2 s^-1, 90% credible; velocity km/s, + = redshift)
B2020 = {"N VII Lya": (24.78, 9.0, 4.0, 5.0, 650.0, 0.9997),
         "O VII": (None, 13.0, 8.0, 9.0, 450.0, 0.994),
         "O VIII Lya": (18.97, 8.0, 7.0, 10.0, 400.0, 0.989)}
O7 = {"r": 21.60, "i": 21.80, "f": 22.10}


def spex_env():
    spex90 = os.environ.get("SPEX90", str(Path.home() / "miniforge3/envs/spex/opt/spex"))
    return dict(os.environ, SPEX90=spex90, LD_LIBRARY_PATH=f"{spex90}/lib", OMP_NUM_THREADS="1", SPEX_NCORE="1",
                OMP_STACKSIZE="128M", PATH=f"{spex90}/bin:" + os.environ.get("PATH", ""))


def run_spex(lines, cwd, timeout=10800):
    cwd.mkdir(parents=True, exist_ok=True)
    (cwd / "run.com").write_text("\n".join(lines) + "\n")
    p = subprocess.run(["spex"], input="\n".join(lines) + "\n", cwd=cwd, env=spex_env(), capture_output=True,
                       text=True, timeout=timeout)
    (cwd / "stdout.txt").write_text(p.stdout)
    for f in cwd.glob("spex*.dum"):
        f.unlink()
    return p.stdout


# ----------------------------------------------------------------------------------------------------------- stage
def stage():
    SPEX_DIR.mkdir(parents=True, exist_ok=True)
    mask = []
    for k, (obsid, tag) in enumerate(OBS):
        src = REPO / "products" / obsid / "rgs" / "spex"
        for inst in ("rgs1", "rgs2"):
            for ext in ("spo", "res"):
                shutil.copyfile(src / f"{inst}_Full_spex.{ext}", SPEX_DIR / f"{inst}_{tag}_spex.{ext}")
        for ln in (src / "rgs_mask_ignore_o1.com").read_text().splitlines():
            m = re.match(r"ign ins (\d+) (.*)", ln)
            if m:
                mask.append(f"ign ins {2 * k + int(m.group(1))} {m.group(2)}")
        if len(INST) > len(INST_O1):          # order 2: files from port_to_spex.py --orders 2 --out-base .../o2/
            for inst in ("rgs1", "rgs2"):
                for ext in ("spo", "res"):
                    shutil.copyfile(src / "o2" / f"{inst}_Full_spex.{ext}", SPEX_DIR / f"{inst}o2_{tag}_spex.{ext}")
            for ln in (src / "rgs_mask_ignore_o2.com").read_text().splitlines():
                m = re.match(r"ign ins (\d+) (.*)", ln)
                if m:
                    mask.append(f"ign ins {len(INST_O1) + 2 * k + int(m.group(1))} {m.group(2)}")
    (J / "baseline").mkdir(parents=True, exist_ok=True)
    (J / "baseline" / "mask.com").write_text("\n".join(mask) + "\n")
    json.dump({"obs": OBS, "instrument_order": INST}, open(SPEX_DIR / "staging.json", "w"), indent=1)
    print(f"staged {len(INST)} spectra and {len(mask)} mask lines in {SPEX_DIR}")


# ------------------------------------------------------------------------------------------------------ model text
def model_lines(data_prefix, mask_path, binned=True, pow_=False, gaus=False):
    n = len(INST)
    L = [f"data {data_prefix}{r}_{iv}_spex {data_prefix}{r}_{iv}_spex" for r, iv in INST]
    L += ["abun reset", "dist 13.0 kpc",
          f"ign ins 1:{n} 0.0:1000.0 unit a", f"use ins 1:{n} reg 1 0.0:1000.0 unit a",
          f"ign ins 1:{n} reg 1 0.0:{LAM_MIN} unit a", f"ign ins 1:{n} reg 1 {LAM_MAX}:1000.0 unit a",
          f"log exe {mask_path}"]
    if binned:
        L += [f"obin ins 1:{n} reg 1 {LAM_MIN}:{LAM_MAX} unit a"]
    comps = ["hot", "hot", "bb"] + (["pow"] if pow_ else []) + (["gaus"] if gaus else [])
    L += [f"com {c}" for c in comps]
    for i in range(3, len(comps) + 1):
        L += [f"com rel {i} 2,1"]
    L += ["sector copy 1"]
    return L, comps


OPT = {"pcf": False, "galfree": False}   # set from the baseline summary ("options") or the fit command line


def par_lines(p, comps, fit_free):
    """p: dict of parameter values; fit_free: thaw the continuum (True) or freeze everything at p (False).
    OPT["pcf"]: local absorber partially covering (fcov free); OPT["galfree"]: Galactic N_H free (0-1e22)."""
    n = len(INST)
    L = []
    for sec in (1, 2):
        L += [f"par {sec} 1 t v 1e-6", f"par {sec} 1 t stat frozen", f"par {sec} 1 nh v {GAL_NH}",
              f"par {sec} 1 nh stat frozen", f"par {sec} 2 t v 1e-6", f"par {sec} 2 t stat frozen",
              f"par {sec} 2 nh v {p['nh']}", f"par {sec} 2 nh range 0:10",
              f"par {sec} 1 nh v {p.get('galnh', GAL_NH)}", f"par {sec} 1 nh range 0:0.01",
              f"par {sec} 2 fcov v {p.get('fcov', 1.0)}",
              f"par {sec} 3 t v {p['kt']}", f"par {sec} 3 norm v {p['bbn']}"]
        if "pow" in comps:
            L += [f"par {sec} 4 gamm v {p.get('gamm', 2.0)}", f"par {sec} 4 norm v {p.get('pown', 0.01)}"]
    for par in ("1 nh", "2 nh", "2 fcov", "3 t", "3 norm") + (("4 gamm", "4 norm") if "pow" in comps else ()):
        L += [f"par 2 {par} couple 1 {par}"]
    st = "thawn" if fit_free else "frozen"
    L += [f"par 1 2 nh stat {st}", f"par 1 3 t stat {st}", f"par 1 3 norm stat {st}"]
    if OPT["pcf"]:
        L += [f"par 1 2 fcov stat {st}"]
    if OPT["galfree"]:
        L += [f"par 1 1 nh stat {st}"]
    if "pow" in comps:
        L += [f"par 1 4 gamm stat {st}", f"par 1 4 norm stat {st}", "par 1 4 gamm range 0:8"]
    L += ["par -1 1 norm stat frozen"]
    for i in range(2, n + 1):
        L += [f"par -{i} 1 norm v {p.get(f'ins{i}', 1.0)}", f"par -{i} 1 norm stat {st}"]
    if "gaus" in comps:
        g = comps.index("gaus") + 1
        for sec in (1, 2):
            L += [f"par {sec} {g} type v 1", f"par {sec} {g} norm range -1e10:1e10", f"par {sec} {g} norm v 0"]
        L += [f"par 2 {g} norm couple 1 {g} norm", f"par 2 {g} w couple 1 {g} w",
              f"par 2 {g} awid couple 1 {g} awid", f"par 1 {g} norm stat frozen"]
    return L


def parse_fit(text, comps):
    out = {}
    m = re.findall(r"C-statistic\s*:\s*([0-9.]+)", text)
    out["C"] = float(m[-1]) if m else None
    m = re.findall(r"Expected C-stat\s*:\s*([0-9.]+)\s*\+/-\s*([0-9.]+)", text)
    out["C_expected"], out["C_expected_rms"] = (float(m[-1][0]), float(m[-1][1])) if m else (None, None)
    names = {"1 nh": "galnh", "2 fcov": "fcov", "2 nh": "nh", "3 t": "kt", "3 norm": "bbn", "4 gamm": "gamm", "4 norm": "pown"}
    for key, name in names.items():
        a, b = key.split()
        m = re.findall(rf"Parameter\s+1\s+{a}\s+{b}\s*:\s*([-0-9.Ee+]+)\s+Errors:\s*([-0-9.Ee+]+)\s*,\s*([-0-9.Ee+]+)", text)
        if m:
            v, lo, hi = map(float, m[-1])
            out[name] = v
            out[name + "_err"] = [lo, hi]
    for i, v in re.findall(r"Instrument\s+(\d+) region\s+1 has norm\s+([-0-9.E+]+)", text):
        out[f"ins{int(i)}"] = float(v)
    for i in range(2, len(INST) + 1):
        m = re.findall(rf"Parameter\s+-{i}\s+1\s+norm\s*:\s*([-0-9.Ee+]+)\s+Errors:\s*([-0-9.Ee+]+)\s*,\s*([-0-9.Ee+]+)", text)
        if m:
            v, lo, hi = map(float, m[-1])
            out[f"ins{i}"], out[f"ins{i}_err"] = v, [lo, hi]
    return out


# ------------------------------------------------------------------------------------------------------------- fit
def fit(pow_=False, tag=None):
    tag = tag or ("baseline" + ("_pow" if pow_ else "") + ("_pcf" if OPT["pcf"] else "") + ("_gal" if OPT["galfree"] else ""))
    d = J / tag
    d.mkdir(parents=True, exist_ok=True)
    if tag != "baseline":
        shutil.copyfile(J / "baseline" / "mask.com", d / "mask.com")
    L, comps = model_lines("../../", "mask", binned=True, pow_=pow_)
    start = {"nh": 0.3 if OPT["pcf"] else 0.003, "fcov": 0.5, "kt": 0.44, "bbn": 1e-8, "gamm": 2.0, "pown": 0.05, "ins2": 1.0, "ins3": 1.0, "ins4": 1.0}
    L = ["log out fit"] + L + par_lines(start, comps, True)
    L += ["fit stat cstat", "fit iter 200", "fit", "fit", "fit", "calc", "par show free",
          "error 1 2 nh", "error 1 3 t", "error 1 3 norm"]
    if OPT["pcf"]:
        L += ["error 1 2 fcov"]
    if OPT["galfree"]:
        L += ["error 1 1 nh"]
    if pow_:
        L += ["error 1 4 gamm", "error 1 4 norm"]
    L += [f"error -{i} 1 norm" for i in range(2, len(INST) + 1)]
    L += ["plot dev null", "plot type data", "plot ux a", "plot adum rgs_data overwrite", "quit"]
    (d / "fit.com").write_text("\n".join(L) + "\n")
    with open(d / "fit.com") as fh:
        p = subprocess.run(["spex"], stdin=fh, cwd=d, env=spex_env(), capture_output=True, text=True, timeout=10800)
    (d / "stdout.txt").write_text(p.stdout)
    for f in d.glob("spex*.dum"):
        f.unlink()
    res = parse_fit(p.stdout, comps)
    res.update({"components": comps, "options": dict(OPT), "instrument_order": INST, "returncode": p.returncode})
    (d / "summary.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))
    return res


def frozen_header(gaus=True, data_prefix="../../../", mask="../../baseline/mask"):
    """Batch lines for the baseline model with every parameter frozen at its best fit (+ optional Gaussian)."""
    summ = json.loads((J / "baseline" / "summary.json").read_text())
    OPT.update(summ.get("options", {}))
    L, comps = model_lines(data_prefix, mask, binned=True, pow_="pow" in summ["components"], gaus=gaus)
    return L + par_lines(summ, comps, False), comps


# ----------------------------------------------------------------------------------------------------------- dumps
def dumps():
    summ = json.loads((J / "baseline" / "summary.json").read_text())
    OPT.update(summ.get("options", {}))
    # per-channel (unbinned) dump, as 2020 fast/chan_dump.com
    L, comps = model_lines("../../../", "../../baseline/mask", binned=False, pow_="pow" in summ["components"], gaus=True)
    L += par_lines(summ, comps, False)
    L += ["fit stat cstat", "calc", "plot dev null", "plot type data", "plot ux a", "plot adum chan overwrite", "quit"]
    (J / "fast").mkdir(parents=True, exist_ok=True)
    out = run_spex([ln.replace("../../../", "../../../") for ln in L], J / "fast" / "chan_run")
    shutil.move(str(J / "fast" / "chan_run" / "chan.qdp"), str(J / "fast" / "chan.qdp"))
    print("chan dump:", re.findall(r"C-statistic\s*:\s*([0-9.]+)", out)[-1:], "(unbinned)")
    # absorber transmission: model with and without the hot absorbers (as 2020 fast/trans/t.com)
    L, comps = model_lines("../../../", "../../baseline/mask", binned=True, pow_="pow" in summ["components"], gaus=True)
    L += par_lines(summ, comps, False)
    g = comps.index("gaus") + 1
    L += ["fit stat cstat", "calc", f"com del {g}", "calc", "plot dev null", "plot type model", "plot ux kev",
          "plot adum abs overwrite", "par 1 1 nh v 0", "par 1 2 nh v 0", "par 2 1 nh v 0", "par 2 2 nh v 0", "calc",
          "plot adum unabs overwrite", "quit"]
    run_spex(L, J / "fast" / "trans")
    print("trans dumps:", sorted(f.name for f in (J / "fast" / "trans").glob("*.qdp")))


def setup():
    return F.Setup(obsid=WS, joint=J.name, inst=INST)


# -------------------------------------------------------------------------------------------------------- validate
def validate(points):
    S = setup()
    c0 = F.cstat(S.n_bin, S.mu_bin)
    summ = json.loads((J / "baseline" / "summary.json").read_text())
    print(f"baseline C: fast {c0:.2f}   SPEX {summ['C']:.2f}   bins {len(S.n_bin)}")
    print("max |source counts dump - .spo| per spectrum:", [round(p["srcchk"], 3) for p in S.parts])
    hdr, comps = frozen_header(gaus=True)
    g = comps.index("gaus") + 1
    L = hdr + ["fit stat cstat", "calc", "fit", f"par 1 {g} norm stat thawn"]
    for v in (100, 1000):
        for lam in points:
            L += [f"par 1 {g} w v {lam:.4f}", f"par 1 {g} awid v {lam * v / C_KMS:.5f}", f"par 1 {g} norm v 0", "fit"]
    L += ["quit"]
    out = run_spex(L, J / "validate" / "run")
    cs = [float(x) for x in re.findall(r"C-statistic\s*:\s*([0-9.]+)", out)]
    base, rest = cs[0], cs[2:] if len(cs) > 2 * len(points) + 1 else cs[1:]
    rest = rest[-2 * len(points):]
    k = 0
    worst = 0.0
    for v in (100, 1000):
        T = S.templates(points, v)
        a, c = F.fit_norms(S.n_bin, S.mu_bin, T)
        for j, lam in enumerate(points):
            dspex, dfast = base - rest[k], c0 - c[j]
            worst = max(worst, abs(dspex - dfast))
            print(f"  {v:5d} km/s {lam:6.2f} A: dC SPEX {dspex:7.3f}  fast {dfast:7.3f}  amp {a[j]:+.3e}")
            k += 1
    print(f"worst |dC SPEX - fast| = {worst:.3f}")


# ------------------------------------------------------------------------------------------------------------ scan
def grid():
    return np.round(np.arange(LAM_MIN + 0.02, LAM_MAX - 0.01, 0.02), 4)


def edge_flags(g, tol=0.05):
    rng = {1: [], 2: []}
    for ln in (J / "baseline" / "mask.com").read_text().splitlines():
        m = re.match(r"ign ins (\d+) reg 1 ([0-9.]+):([0-9.]+) unit a", ln)
        if m:
            rng[1 if int(m.group(1)) % 2 else 2].append((float(m.group(2)), float(m.group(3))))
    e = np.array([any(min(abs(l - a), abs(l - b)) <= tol for r in rng.values() for a, b in r) for l in g])
    return e, rng


def scan():
    S = setup()
    c0 = F.cstat(S.n_bin, S.mu_bin)
    g = grid()
    edge, rng = edge_flags(g)
    (J / "fast").mkdir(exist_ok=True)
    summary = {}
    for v in WIDTHS:
        a, c = F.fit_norms(S.n_bin, S.mu_bin, S.templates(g, v))
        dc = c0 - c
        cov = ["+".join(f"RGS{i}" for i in (1, 2) if not any(x <= l <= y for x, y in rng[i])) or "none" for l in g]
        with open(J / "fast" / f"fast_scan_{v}kms.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["lambda_A", "dC", "amp", "sign", "covered_by", "near_mask_edge"])
            for row in zip(g, dc, a, cov, edge):
                w.writerow([f"{row[0]:.3f}", f"{row[1]:.4f}", f"{row[2]:.5e}", "em" if row[2] > 0 else "abs", row[3],
                            int(row[4])])
        top = np.argsort(-dc)[:10]
        summary[v] = [{"lambda_A": float(g[i]), "dC": float(dc[i]), "sign": "em" if a[i] > 0 else "abs",
                       "covered_by": cov[i], "edge": bool(edge[i])} for i in top]
        print(f"\nwidth {v} km/s: top Delta C")
        for t in summary[v]:
            print(f"   {t['lambda_A']:7.3f} A  dC {t['dC']:6.2f}  {t['sign']:3s}  {t['covered_by']:9s}"
                  f"{'  NEAR MASK EDGE' if t['edge'] else ''}")
    (J / "fast" / "scan_summary.json").write_text(json.dumps(summary, indent=1))


# -------------------------------------------------------------------------------------------------------- simulate
def simulate(nsim, seed, ins_err, level_err, save_dir=None):
    """Noise-only simulations, as fast_line_scan.py simulate (refit each spectrum's scale on each fake)."""
    S = setup()
    rng = np.random.default_rng(seed)
    g = grid()
    edge, _ = edge_flags(g)
    Ts = {v: S.templates(g, v) for v in WIDTHS}
    edges = np.cumsum([0] + [p["nbin"] for p in S.parts])
    sl = [slice(a, b) for a, b in zip(edges[:-1], edges[1:])]
    src = S.mu_bin - S.bkg_bin
    out = []
    for i in range(nsim):
        truth = S.bkg_bin.copy()
        lvl = rng.normal(1.0, level_err)
        for k, s_ in enumerate(sl):
            truth[s_] += src[s_] * lvl * (1.0 if k == 0 else rng.normal(1.0, ins_err))
        n = rng.poisson(truth).astype(float)
        mu_fit = S.bkg_bin.copy()
        for s_ in sl:
            sc = 1.0
            for _ in range(30):
                mu = np.maximum(sc * src[s_] + S.bkg_bin[s_], 1e-30)
                gg = np.sum(src[s_] * (1 - n[s_] / mu))
                h = np.sum(src[s_] ** 2 * n[s_] / mu ** 2)
                step = -gg / h
                sc += step
                if abs(step) < 1e-10:
                    break
            mu_fit[s_] += sc * src[s_]
        cb = F.cstat(n, mu_fit)
        rec = {}
        for v, T in Ts.items():
            a, c = F.fit_norms(n, mu_fit, T)
            dc = cb - c
            for sgn, m0 in (("em", a > 0), ("abs", a < 0)):
                for tag, m in (("", m0), ("_noedge", m0 & ~edge)):
                    x = np.r_[np.sort(dc[m])[::-1] if m.any() else np.zeros(3), np.zeros(3)]
                    rec[f"{v}_{sgn}{tag}"] = [float(x[0]), float(x[1]), float(x[2]), int((dc[m] >= 9).sum()),
                                              int((dc[m] >= 16).sum())]
        out.append(rec)
        if (i + 1) % 100 == 0:
            print(f"  {i + 1} simulations", flush=True)
            (Path(save_dir or J / "fast") / f"sims_seed{seed}_n{nsim}.json").write_text(json.dumps(out))
    d = Path(save_dir or J / "fast")
    d.mkdir(parents=True, exist_ok=True)
    (d / f"sims_seed{seed}_n{nsim}.json").write_text(json.dumps(out))


def load_sims():
    sims = []
    for f in sorted((J / "fast").glob("sims_seed*_n*.json")):
        sims += json.loads(f.read_text())
    return sims


def pval(maxima, obs):
    k = int(np.sum(np.asarray(maxima) >= obs))
    p = (k + 1) / (len(maxima) + 1)
    return p, float(normal.isf(p))


def significance():
    sims = load_sims()
    print(f"{len(sims)} noise-only simulations")
    allk = [f"{v}_{s}" for v in WIDTHS for s in ("em", "abs")]
    res = {"n_sims": len(sims), "noise_max_percentiles_50_90_99": {}, "peaks": []}
    for v in WIDTHS:
        for sg in ("em", "abs"):
            m = [s[f"{v}_{sg}"][0] for s in sims]
            res["noise_max_percentiles_50_90_99"][f"{v}_{sg}"] = list(np.percentile(m, [50, 90, 99]))
    m_all = [max(s[k][0] for k in allk) for s in sims]
    res["noise_max_percentiles_50_90_99"]["any"] = list(np.percentile(m_all, [50, 90, 99]))
    print("noise max dC (any width/sign) 50/90/99%:", np.round(np.percentile(m_all, [50, 90, 99]), 1))
    for v in WIDTHS:
        d = list(csv.DictReader(open(J / "fast" / f"fast_scan_{v}kms.csv")))
        for sg in ("em", "abs"):
            rows = [r for r in d if r["sign"] == sg]
            r = max(rows, key=lambda r: float(r["dC"]))
            dc = float(r["dC"])
            pa = pval([s[f"{v}_{sg}"][0] for s in sims], dc)
            pc = pval(m_all, dc)
            print(f"  {v:5d} {sg:3s}: peak dC {dc:6.2f} at {float(r['lambda_A']):6.2f} A ({r['covered_by']})"
                  f"{' edge' if r['near_mask_edge'] == '1' else ''} | p(same width, sign) {pa[0]:.4f} [{pa[1]:.1f} sig]"
                  f"  p(whole search) {pc[0]:.4f} [{pc[1]:.1f} sig]")
            res["peaks"].append({"width": v, "sign": sg, "lambda_A": float(r["lambda_A"]), "dC": dc,
                                 "covered_by": r["covered_by"], "edge": r["near_mask_edge"] == "1",
                                 "p_same": pa, "p_whole": pc})
    (J / "fast" / "global_significance.json").write_text(json.dumps(res, indent=1))
    return res, m_all


# ----------------------------------------------------------------------------------------------------------- lines
def interval(S, t, dchi=DCHI):
    n, mu0 = S.n_bin, S.mu_bin
    a, c = F.fit_norms(n, mu0, t[None, :])
    a, cb = float(a[0]), float(c[0])
    f = lambda x: F.cstat(n, mu0 + x * t) - (cb + dchi)  # noqa: E731
    step = max(abs(a), 1e-4)
    hi = a + step
    while f(hi) < 0:
        step *= 2
        hi = a + step
    a_hi = brentq(f, a, hi)
    with np.errstate(divide="ignore"):
        a_min = np.max(np.where(t > 0, -mu0 / t, -np.inf)) * 0.999999
    a_lo = a_min if f(a_min) < 0 else brentq(f, a_min, a)
    return a, a_lo, a_hi, cb


def lines():
    """Buisson's three lines at their 2019 velocity and at rest (unresolved and 1000 km/s): flux (1e-6 ph/cm2/s,
    absorber-corrected, as their strengths), 90% interval, local dC, Delta C of their central flux, and the global
    p of that dC in the blind scan (same width and sign; whole search)."""
    S = setup()
    c0 = F.cstat(S.n_bin, S.mu_bin)
    sims = load_sims()
    allk = [f"{v}_{s}" for v in WIDTHS for s in ("em", "abs")]
    m_all = [max(s[k][0] for k in allk) for s in sims] if sims else None
    out = []
    print(f"{'line':22s} {'v':>5s} {'FWHM':>5s} | {'flux 1e-6, 90%':>26s} | {'Buisson':>12s} | {'dC':>6s} "
          f"{'loc sig':>7s} {'dC(B flux)':>10s} | {'p_glob(same)':>12s} {'p_glob(all)':>11s}")
    for name, (lam0, fB, loB, hiB, vB, post) in B2020.items():
        for v in (vB, 0.0):
            for w in (100, 1000):
                if name == "O VII":
                    tt = {f"O VII {k}": S.templates([l * (1 + v / C_KMS)], w)[0] for k, l in O7.items()}
                    tt["O VII r+i+f (equal)"] = sum(tt.values()) / 3.0
                else:
                    tt = {name: S.templates([lam0 * (1 + v / C_KMS)], w)[0]}
                for lab, t in tt.items():
                    if t.max() <= 0:
                        continue
                    a, alo, ahi, cb = interval(S, t)
                    dc = c0 - cb
                    cB = F.cstat(S.n_bin, S.mu_bin + fB * 1e-2 * t) - cb   # amplitude in ph m^-2 s^-1
                    rec = {"line": lab, "v_kms": v, "fwhm_kms": w, "flux_1e-6": a * 1e2, "lo90_1e-6": alo * 1e2,
                           "hi90_1e-6": ahi * 1e2, "dC_line": dc, "local_sigma_one_sided": float(np.sqrt(max(dc, 0))),
                           "flux_buisson_1e-6": fB, "buisson_P_positive": post, "dC_at_buisson_flux": cB}
                    if sims and a > 0:
                        key = f"{min(WIDTHS, key=lambda x: abs(x - w))}_em"
                        rec["p_global_same"] = pval([s[key][0] for s in sims], dc)
                        rec["p_global_whole"] = pval(m_all, dc)
                    out.append(rec)
                    pg = rec.get("p_global_same", (np.nan, np.nan))
                    pw = rec.get("p_global_whole", (np.nan, np.nan))
                    print(f"{lab:22s} {v:+5.0f} {w:5d} | {a * 1e2:+7.1f} [{alo * 1e2:+7.1f}, {ahi * 1e2:+7.1f}] | "
                          f"{fB:4.0f} -{loB:.0f}/+{hiB:.0f} | {dc:6.2f} {np.sqrt(max(dc, 0)):7.2f} {cB:10.2f} | "
                          f"{pg[0]:12.4f} {pw[0]:11.4f}")
    (J / "fast" / "buisson_lines.json").write_text(json.dumps(out, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["stage", "fit", "dumps", "validate", "scan", "simulate", "significance", "lines"])
    ap.add_argument("--pow", action="store_true")
    ap.add_argument("--pcf", action="store_true", help="partially covering local absorber")
    ap.add_argument("--galfree", action="store_true", help="Galactic N_H free")
    ap.add_argument("--tag", help="fit output directory name (default from the options)")
    ap.add_argument("--nsim", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--ins-err", type=float, default=0.03)
    ap.add_argument("--level-err", type=float, default=0.03)
    ap.add_argument("--save-dir")
    ap.add_argument("--points", default="18.97,21.60,22.10,24.78,24.84,12.13,9.17")
    ap.add_argument("--orders", choices=["1", "12"], default="1", help="12: add RGS order 2 (own workspace)")
    a = ap.parse_args()
    configure(a.orders)
    if a.mode == "stage":
        stage()
    elif a.mode == "fit":
        OPT.update(pcf=a.pcf, galfree=a.galfree)
        fit(pow_=a.pow, tag=a.tag)
    elif a.mode == "dumps":
        dumps()
    elif a.mode == "validate":
        validate([float(x) for x in a.points.split(",")])
    elif a.mode == "scan":
        scan()
    elif a.mode == "simulate":
        simulate(a.nsim, a.seed, a.ins_err, a.level_err, a.save_dir)
    elif a.mode == "significance":
        significance()
    elif a.mode == "lines":
        lines()


if __name__ == "__main__":
    main()
