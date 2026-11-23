#!/usr/bin/env python
"""Phase A2: pn timing-mode background decision.

Questions:
  1. How much source light (PSF wings) is in candidate background columns?
     -> compare their rate out of eclipse (Persistent interval) with eclipse totality,
        when the direct source is blocked.
  2. How large is the true (particle + sky) background relative to the source,
     per energy band and per interval?  If it is negligible everywhere, do not subtract.
  3. Does the choice change the high-energy spectrum (Fe K band, >8 keV)?

Needs a7 output (eclipse totality GTI). Writes products/<obsid>/phase_a/a2/.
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

REPO = Path(__file__).resolve().parents[2]
SRC_RAWX = (27, 47)
BKG_CANDIDATES = {"RAWX 3-5": (3, 5), "RAWX 3-8": (3, 8), "RAWX 1-3": (1, 3),
                  "RAWX 58-63": (58, 63), "RAWX 9-20": (9, 20)}
BANDS_KEV = [(0.5, 1), (1, 2), (2, 4), (4, 6), (6, 8), (8, 10), (10, 12)]
INTERVALS = {
    "Persistent": [(701642768.492053, 701658528.492053)],
    "Dipping": [(701596278.492053, 701625198.492053)],
    "Shallow": [(701592818.492053, 701596278.492053), (701625198.492053, 701628548.492053),
                (701632768.492053, 701642768.492053), (701658528.492053, 701675918.492053)],
}


def intersect(a, b):
    out = []
    for s1, e1 in a:
        for s2, e2 in b:
            s, e = max(s1, s2), min(e1, e2)
            if e > s:
                out.append((s, e))
    return out


def in_windows(t, wins):
    m = np.zeros(len(t), bool)
    for s, e in wins:
        m |= (t >= s) & (t < e)
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--obsid", default="0865600201")
    args = ap.parse_args()
    pn = REPO / "products" / args.obsid / "pn"
    a7 = REPO / "products" / args.obsid / "phase_a" / "a7"
    out = REPO / "products" / args.obsid / "phase_a" / "a2"
    out.mkdir(parents=True, exist_ok=True)

    with fits.open(pn / "pn_clean.evt") as h:
        d = h["EVENTS"].data
        sel = (d["FLAG"] == 0) & (d["PATTERN"] <= 4) & (d["PI"] >= 500) & (d["PI"] < 12000)
        t, rawx, pi = (np.asarray(d[k][sel]) for k in ("TIME", "RAWX", "PI"))
        gti = [tuple(r) for r in np.column_stack([h["STDGTI04"].data["START"], h["STDGTI04"].data["STOP"]])]
        badpix = h["BADPIX04"].data
        bad_cols = sorted(set(int(x) for x, y in zip(badpix["RAWX"], badpix["YEXTENT"]) if y >= 150))

    ecl = [tuple(map(float, ln.split())) for ln in open(a7 / "gti_eclipse_totality.txt") if not ln.startswith("#")]
    windows = {"Eclipse totality": intersect(ecl, gti)}
    for k, v in INTERVALS.items():
        windows[k] = intersect(v, gti)
    expo = {k: sum(e - s for s, e in v) for k, v in windows.items()}

    def ncols(r):
        return sum(1 for c in range(r[0], r[1] + 1) if c not in bad_cols)

    n_src = ncols(SRC_RAWX)
    edges = np.array([b[0] for b in BANDS_KEV] + [BANDS_KEV[-1][1]]) * 1000

    def band_rates(wname, r):
        m = in_windows(t, windows[wname]) & (rawx >= r[0]) & (rawx <= r[1])
        c, _ = np.histogram(pi[m], edges)
        return c, c / expo[wname]

    table = {"exposure_s": expo, "bad_full_columns": bad_cols, "n_src_cols": n_src, "bands_keV": BANDS_KEV,
             "regions": {}}
    regions = {"SRC RAWX 27-47": SRC_RAWX, **BKG_CANDIDATES}
    for rname, r in regions.items():
        table["regions"][rname] = {"ncols": ncols(r)}
        for wname in windows:
            c, rate = band_rates(wname, r)
            table["regions"][rname][wname] = {"counts": c.tolist(), "rate": rate.tolist()}

    # --- Derived quantities ---
    lines = []
    P = lambda x: " ".join(f"{v:9.4f}" for v in x)  # noqa: E731
    hdr = " " * 34 + " ".join(f"{a:>4.1f}-{b:<4.1f}" for a, b in BANDS_KEV)
    lines.append("Rates in c/s, scaled to the 21-column source width where marked [src-scaled].")
    lines.append(hdr)
    src_p = np.array(table["regions"]["SRC RAWX 27-47"]["Persistent"]["rate"])
    src_e = np.array(table["regions"]["SRC RAWX 27-47"]["Eclipse totality"]["rate"])
    lines.append(f"{'SRC Persistent':34s}{P(src_p)}")
    lines.append(f"{'SRC Eclipse totality':34s}{P(src_e)}")
    derived = {}
    for rname, r in BKG_CANDIDATES.items():
        sc = n_src / table["regions"][rname]["ncols"]
        bp = np.array(table["regions"][rname]["Persistent"]["rate"]) * sc
        be = np.array(table["regions"][rname]["Eclipse totality"]["rate"]) * sc
        cp = np.array(table["regions"][rname]["Persistent"]["counts"])
        ce = np.array(table["regions"][rname]["Eclipse totality"]["counts"])
        err_p = np.sqrt(np.maximum(cp, 1)) / expo["Persistent"] * sc
        err_e = np.sqrt(np.maximum(ce, 1)) / expo["Eclipse totality"] * sc
        contam = bp - be
        contam_err = np.hypot(err_p, err_e)
        derived[rname] = {"bkg_persistent_srcscaled": bp.tolist(), "bkg_eclipse_srcscaled": be.tolist(),
                          "source_leak_srcscaled": contam.tolist(), "source_leak_err": contam_err.tolist(),
                          "leak_frac_of_src": (contam / src_p).tolist(),
                          "true_bkg_frac_of_src_persistent": (be / src_p).tolist()}
        lines.append(f"{rname + ' Persist [src-scaled]':34s}{P(bp)}")
        lines.append(f"{rname + ' Eclipse [src-scaled]':34s}{P(be)}")
        lines.append(f"{rname + ' leak = P - E':34s}{P(contam)}   (+- {P(contam_err)})")
    # True bkg vs source for each interval, using RAWX 3-8 during eclipse as the particle+sky estimate
    be = np.array(derived["RAWX 3-8"]["bkg_eclipse_srcscaled"])
    lines.append("")
    lines.append("True background (RAWX 3-8 during eclipse, src-scaled) as % of source rate:")
    lines.append(hdr)
    for iname in INTERVALS:
        s = np.array(table["regions"]["SRC RAWX 27-47"][iname]["rate"])
        lines.append(f"{iname:34s}" + " ".join(f"{100 * b / x:9.2f}" for b, x in zip(be, s)))
        derived.setdefault("bkg_pct_of_src", {})[iname] = (100 * be / s).tolist()
    # Residual source-column emission during totality beyond the particle bkg (scattered/halo)
    lines.append(f"{'SRC eclipse excess over bkg':34s}{P(src_e - be)}")
    lines.append(f"{'  as % of Persistent src':34s}" + " ".join(f"{100 * (a - b) / c:9.2f}" for a, b, c in zip(src_e, be, src_p)))
    derived["src_eclipse_excess_pct_of_persistent"] = (100 * (src_e - be) / src_p).tolist()

    txt = "\n".join(lines)
    print(txt)
    (out / "a2_background_table.txt").write_text(txt + "\n")
    with open(out / "a2_background.json", "w") as f:
        json.dump({"table": table, "derived": derived}, f, indent=1)

    # --- Fine spectra plot (counts/s/keV), src-scaled ---
    fe = np.arange(500, 12001, 250)
    fc = 0.5 * (fe[1:] + fe[:-1]) / 1000
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.5))
    for wname, ls in (("Persistent", "-"), ("Eclipse totality", "--")):
        for rname, r, col in (("SRC 27-47", SRC_RAWX, "k"), ("BKG 3-8", (3, 8), "tab:blue"),
                              ("RAWX 58-63", (58, 63), "tab:orange")):
            m = in_windows(t, windows[wname]) & (rawx >= r[0]) & (rawx <= r[1])
            c, _ = np.histogram(pi[m], fe)
            sc = n_src / ncols(r)
            ax[0].step(fc, c / expo[wname] / 0.25 * sc, where="mid", ls=ls, color=col, lw=0.9,
                       label=f"{rname} {wname}")
    ax[0].set_xscale("log")
    ax[0].set_yscale("log")
    ax[0].set_xlabel("energy (keV)")
    ax[0].set_ylabel("c/s/keV (scaled to 21 source columns)")
    ax[0].legend(fontsize=7)
    ax[0].set_title("Source vs background columns, in and out of eclipse")
    for iname, col in (("Persistent", "tab:green"), ("Shallow", "tab:orange"), ("Dipping", "tab:red")):
        ax[1].plot([np.mean(b) for b in BANDS_KEV], derived["bkg_pct_of_src"][iname], "o-", color=col, label=iname)
    ax[1].plot([np.mean(b) for b in BANDS_KEV], 100 * np.array(derived["RAWX 3-5"]["leak_frac_of_src"]), "s--",
               color="0.4", label="source leak into RAWX 3-5 (% of src)")
    ax[1].set_xscale("log")
    ax[1].set_yscale("log")
    ax[1].set_xlabel("energy (keV)")
    ax[1].set_ylabel("%")
    ax[1].axhline(1, color="0.7", lw=0.5)
    ax[1].legend(fontsize=8)
    ax[1].set_title("True bkg (eclipse RAWX 3-8) as % of source")
    fig.tight_layout()
    fig.savefig(out / "a2_background.png", dpi=150)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
