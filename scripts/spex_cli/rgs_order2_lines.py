#!/usr/bin/env python
"""What RGS order 2 adds: the < 19 A lines with order 1 alone and with orders 1+2, in 2019 and 2020.

Order 2 covers ~7-19 A (phase_a/a3/rgs*_o2_mask.csv), so it helps O VIII, Fe XVII, Ne IX/X and Mg XI/XII, and not
O VII or N VII. Workspaces (frozen continua, fast numpy setups, both validated against SPEX):
  2019: products/2019_joint/rgs/spex/joint_O1201_O1701[_o12]     (rgs_2019_check.py [--orders 12])
  2020: products/0865600201/rgs/spex/joint_Persistent_Shallow[_o12]  (rgs_joint_fit.py [--orders 12] [--dumps])
For each line at rest (and the 2019 velocity of +300 km/s from the O VII triplet, o7_triplet_check.py), FWHM 100
and 1000 km/s: photon flux (1e-6 ph cm^-2 s^-1, absorber-corrected), 90% interval (Delta C 2.706), local Delta C.
Also the Ne IX triplet (r, i, f free) at a common velocity, and the 2020 order 1+2 blind-scan peaks below 19.3 A.
Output: products/2019_joint/rgs/spex/order2_lines.json.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fast_line_scan as F  # noqa: E402
import rgs_2019_check as R19  # noqa: E402
import rgs_joint_fit as RJ  # noqa: E402
from o7_triplet_check import fit_multi  # noqa: E402

C_KMS = F.C_KMS
LINES = [("O VIII Lya", 18.97), ("Fe XVII 17.05", 17.05), ("Fe XVII 15.01", 15.01), ("Ne IX r", 13.447),
         ("Ne IX i", 13.553), ("Ne IX f", 13.699), ("Fe XIX 13.52", 13.525), ("Ne X Lya", 12.134),
         ("Mg XI r", 9.169), ("Mg XII Lya", 8.421)]
NE9 = {"r": 13.447, "i": 13.553, "f": 13.699}
OUT = F.REPO / "products" / "2019_joint" / "rgs" / "spex" / "order2_lines.json"


def setups():
    iv = ["Persistent", "Shallow"]
    return {
        ("2019", "o1"): F.Setup(obsid="2019_joint", joint="joint_O1201_O1701", inst=R19.INST_O1),
        ("2019", "o12"): F.Setup(obsid="2019_joint", joint="joint_O1201_O1701_o12",
                                 inst=R19.INST_O1 + [(r + "o2", t) for r, t in R19.INST_O1]),
        ("2020", "o1"): F.Setup(joint="joint_Persistent_Shallow", inst=RJ.instruments(iv, "1")),
        ("2020", "o12"): F.Setup(joint="joint_Persistent_Shallow_o12", inst=RJ.instruments(iv, "12")),
    }


def one_line(S, lam, v, w):
    t = S.templates([lam * (1 + v / C_KMS)], w)[0]
    if t.sum() <= 0:
        return None
    a, alo, ahi, cb = R19.interval(S, t)
    return {"flux": a * 1e2, "lo90": alo * 1e2, "hi90": ahi * 1e2, "dC": float(F.cstat(S.n_bin, S.mu_bin) - cb),
            "counts_per_1e-5": float(t.sum() * 0.1)}


def ne9_triplet(S, w=100):
    c0 = F.cstat(S.n_bin, S.mu_bin)
    best = None
    for v in range(-1500, 1501, 50):
        T = np.vstack([S.templates([l * (1 + v / C_KMS)], w)[0] for l in NE9.values()])
        a, c = fit_multi(S.n_bin, S.mu_bin, T)
        if best is None or c0 - c > best["dC"]:
            best = {"v": v, "dC": float(c0 - c), "r_i_f": (a * 1e2).tolist()}
    return best


def scan_peaks(jdir, w, lam_max=19.3, n=8):
    rows = list(csv.DictReader(open(jdir / "fast" / f"fast_scan_{w}kms.csv")))
    lam = np.array([float(r["lambda_A"]) for r in rows])
    dc = np.array([float(r["dC"]) for r in rows])
    amp = np.array([float(r["amp"]) for r in rows])
    loc = [i for i in range(1, len(dc) - 1) if dc[i] >= dc[i - 1] and dc[i] >= dc[i + 1] and lam[i] < lam_max]
    loc = sorted(loc, key=lambda i: -dc[i])[:n]
    return [{"lambda_A": float(lam[i]), "dC": float(dc[i]), "sign": "em" if amp[i] > 0 else "abs"} for i in loc]


def scan_2020(S, jdir):
    """Blind scan of the 2020 order 1+2 spectrum, same grid and widths as the order-1 scan."""
    g = np.round(np.arange(7.02, 27.99, 0.02), 4)
    c0 = F.cstat(S.n_bin, S.mu_bin)
    for w in (100, 1000, 3000):
        a, c = F.fit_norms(S.n_bin, S.mu_bin, S.templates(g, w))
        np.savetxt(jdir / "fast" / f"fast_scan_{w}kms.csv", np.c_[g, c0 - c, a], delimiter=",",
                   header="lambda_A,dC,amp", comments="")


def main():
    Ss = setups()
    out = {"lines": [], "ne9_triplet": {}, "scan_peaks_2020": {}}
    print(f"{'line':14s} {'v':>5s} {'FWHM':>5s} | " + " | ".join(f"{y} {o:3s} flux [90%] dC" for y, o in Ss))
    for name, lam in LINES:
        for v in (0, 300):
            for w in (100, 1000):
                rec = {"line": name, "lambda_A": lam, "v": v, "fwhm": w}
                cells = []
                for (y, o), S in Ss.items():
                    r = one_line(S, lam, v, w)
                    rec[f"{y}_{o}"] = r
                    cells.append("        no coverage        " if r is None else
                                 f"{r['flux']:+6.1f} [{r['lo90']:+6.1f},{r['hi90']:+6.1f}] {r['dC']:5.1f}")
                out["lines"].append(rec)
                print(f"{name:14s} {v:+5d} {w:5d} | " + " | ".join(cells))
    print("\nNe IX triplet (r, i, f free, common velocity, FWHM 100)")
    for (y, o), S in Ss.items():
        b = ne9_triplet(S)
        out["ne9_triplet"][f"{y}_{o}"] = b
        print(f"  {y} {o:3s}: v {b['v']:+5d}  dC {b['dC']:5.1f}  r/i/f = " + " / ".join(f"{x:+.1f}" for x in b["r_i_f"]))
    j20 = F.REPO / "products" / "0865600201" / "rgs" / "spex"
    scan_2020(Ss[("2020", "o12")], j20 / "joint_Persistent_Shallow_o12")
    print("\n2020 blind-scan peaks below 19.3 A (order 1 alone vs orders 1+2)")
    for w in (100, 1000):
        for o, d in (("o1", "joint_Persistent_Shallow"), ("o12", "joint_Persistent_Shallow_o12")):
            pk = scan_peaks(j20 / d, w)
            out["scan_peaks_2020"][f"{o}_{w}"] = pk
            print(f"  {o:3s} FWHM {w:4d}: " + ", ".join(f"{p['lambda_A']:.2f} {p['sign']} {p['dC']:.1f}" for p in pk[:6]))
    OUT.write_text(json.dumps(out, indent=1))
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
