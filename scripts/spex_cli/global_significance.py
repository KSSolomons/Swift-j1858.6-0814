#!/usr/bin/env python
"""Phase C4: global (look-elsewhere-corrected) significance of the RGS scan peaks from the fast simulations.

For each real-data peak (fast scan CSVs, identical to the SPEX scan within <0.1 in Delta C away from the O I
23.5 A line), p_global = fraction of noise-only simulations whose MAXIMUM Delta C reaches the observed value, for:
  (a) the same width and sign;  (b) the same sign, any of the three widths;  (c) any width, either sign
  (most conservative: the whole search as done). Each with and without mask-edge positions.
`--sub shape` reads the free-continuum-shape scans and simulations (rgs_shape_freedom.py) from fast/shape/.
Binomial 1-sigma uncertainty on p and the Gaussian-equivalent significance (two-sided convention: p = 2*(1-Phi(z))
is NOT used; we quote one-sided z = Phi^-1(1-p), the usual convention for line searches) are reported.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import norm

REPO = Path(__file__).resolve().parents[2]
J = REPO / "products" / "0865600201" / "rgs" / "spex" / "joint_Persistent_Shallow"
WIDTHS = (100, 1000, 3000)
D = J / "fast"          # set from --sub in main()


def load_sims():
    sims = []
    for f in sorted(D.glob("sims_seed*_n*.json")):
        if "seed99" in f.name:
            continue
        sims += json.loads(f.read_text())
    return sims


def real_scan():
    edge = {round(float(r["lambda_A"]), 3): int(r["near_mask_edge"]) for r in csv.DictReader(open(J / "scan" / "scan_100kms.csv"))}
    out = {}
    for v in WIDTHS:
        d = np.genfromtxt(D / f"fast_scan_{v}kms.csv", delimiter=",", names=True)
        out[v] = [(float(l), float(dc), "em" if a > 0 else "abs", edge.get(round(float(l), 3), 0))
                  for l, dc, a in zip(d["lambda_A"], d["dC"], d["amp"])]
    return out


def pval(maxima, obs):
    n = len(maxima)
    k = int(np.sum(np.asarray(maxima) >= obs))
    p = (k + 1) / (n + 1)                      # never quote p = 0 from a finite set
    err = np.sqrt(max(k, 1)) / n
    z = norm.isf(p)
    return p, err, z, k, n


def main():
    global D
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sub", default="", help="sub-directory of fast/ with the scans and simulations (e.g. shape)")
    D = J / "fast" / ap.parse_args().sub
    sims = load_sims()
    real = real_scan()
    n = len(sims)
    print(f"{n} noise-only simulations\n")
    res = {"n_sims": n, "candidates": []}
    # noise maxima per definition
    def mx(keys, tag=""):
        return [max(s[k + tag][0] for k in keys) for s in sims]
    for tag, label in (("", "all positions"), ("_noedge", "mask-edge positions excluded")):
        print(f"=== {label} ===")
        print("noise maximum dC, percentiles 50/90/99:")
        for v in WIDTHS:
            for sg in ("em", "abs"):
                m = mx([f"{v}_{sg}"], tag)
                print(f"   {v:5d} km/s {sg:3s}: {np.percentile(m, 50):5.1f} {np.percentile(m, 90):5.1f} {np.percentile(m, 99):5.1f}")
        allk = [f"{v}_{sg}" for v in WIDTHS for sg in ("em", "abs")]
        m_all = mx(allk, tag)
        print(f"   any width, either sign: {np.percentile(m_all, 50):5.1f} {np.percentile(m_all, 90):5.1f} {np.percentile(m_all, 99):5.1f}")
        # top real peaks per width & sign
        print("\nreal-data peaks and global p:")
        for v in WIDTHS:
            for sg in ("em", "abs"):
                rows = [r for r in real[v] if r[2] == sg and (tag == "" or r[3] == 0)]
                if not rows:
                    continue
                lam, dc, _, e = max(rows, key=lambda r: r[1])
                pa = pval(mx([f"{v}_{sg}"], tag), dc)
                pb = pval(mx([f"{w}_{sg}" for w in WIDTHS], tag), dc)
                pc = pval(m_all, dc)
                print(f"   {v:5d} km/s {sg:3s}: peak dC {dc:5.2f} at {lam:6.2f} A{' (edge)' if e else ''} | "
                      f"p(same width,sign) {pa[0]:.3f}±{pa[1]:.3f} [{pa[2]:.1f}σ]  "
                      f"p(any width) {pb[0]:.3f} [{pb[2]:.1f}σ]  p(whole search) {pc[0]:.3f} [{pc[2]:.1f}σ]")
                res["candidates"].append({"set": label, "width": v, "sign": sg, "lambda_A": lam, "dC": dc, "edge": e,
                                          "p_same": pa[:3], "p_anywidth": pb[:3], "p_whole": pc[:3]})
        print()
    (D / "global_significance.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
