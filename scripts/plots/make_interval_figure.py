#!/usr/bin/env python
"""fig5_intervals: 2020 line fluxes per time interval (rgs_intervals_2020.py lines) against the 2019 flux.
One panel per line (2019 velocity, unresolved); rows = 2020 subsets; shaded band = 2019 90% interval (this work).
Output: products/2019_joint/figures/fig5_intervals_{light,dark}.png"""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / "products" / "2019_joint" / "figures"
L20 = json.loads((REPO / "products/0865600201/rgs/spex/intervals/lines.json").read_text())
L19 = {r["line"]: r for r in json.loads((REPO / "products/2019_joint/rgs/spex/joint_O1201_O1701/fast/buisson_lines.json").read_text())
       if r["fwhm_kms"] == 100 and r["v_kms"] != 0}
THEMES = {"light": dict(bg="#ffffff", ink="#191919", ink2="#666666", grid="#e6e6e6", c19="#257de0", c20="#f47230"),
          "dark": dict(bg="#191919", ink="#efefef", ink2="#9c9c9c", grid="#333333", c19="#338ced", c20="#e76624")}
ROWS = [("P", "Persistent"), ("S", "Shallow"), ("D_unabs", "Dips, line unabsorbed"), ("D_abs", "Dips, line absorbed"),
        ("PS", "Persistent + Shallow"), ("PSD_unabs", "All, line unabsorbed in dips"), ("PSD_abs", "All, line absorbed in dips")]
PANELS = [("N VII Lya", "N VII Lyα"), ("O VIII Lya", "O VIII Lyα"), ("O VII r", "O VII r"), ("O VII i", "O VII i"), ("O VII f", "O VII f")]
for name, th in THEMES.items():
    fig, axes = plt.subplots(1, 5, figsize=(13, 4.4), sharey=True, facecolor=th["bg"])
    for ax, (key, title) in zip(axes, PANELS):
        ax.set_facecolor(th["bg"])
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.spines["bottom"].set_color(th["grid"])
        ax.tick_params(colors=th["ink2"], labelsize=8.5, left=False)
        ax.xaxis.grid(True, color=th["grid"], lw=0.6)
        ax.set_axisbelow(True)
        r20 = next(r for r in L20 if r["line"] == key and r["fwhm_kms"] == 100 and r["v_kms"] != 0)
        r19 = L19[key]
        ax.axvspan(r19["lo90_1e-6"], r19["hi90_1e-6"], color=th["c19"], alpha=0.16, lw=0)
        ax.axvline(r19["flux_1e-6"], color=th["c19"], lw=1.4)
        ax.axvline(0, color=th["ink2"], lw=0.8)
        for i, (k, lab) in enumerate(ROWS):
            y = len(ROWS) - 1 - i
            d = r20["subsets"].get(k)
            if not d:
                continue
            hi = min(d["hi90_1e-6"], 60)
            ax.plot([d["lo90_1e-6"], hi], [y, y], color=th["c20"], lw=2.2, solid_capstyle="round")
            ax.plot(d["flux_1e-6"], y, "o", color=th["c20"], ms=7, mec=th["bg"], mew=1.8)
            if d["hi90_1e-6"] > 60:
                ax.annotate("", (62, y), (57, y), arrowprops=dict(arrowstyle="->", color=th["c20"], lw=1.6))
        ax.set_xlim(-25, 62)
        ax.set_title(title, loc="left", fontsize=10, color=th["ink"])
        ax.set_xlabel("flux (10⁻⁶ ph cm⁻² s⁻¹)", fontsize=8.5, color=th["ink2"])
    axes[0].set_yticks(range(len(ROWS)))
    axes[0].set_yticklabels([r[1] for r in ROWS[::-1]], fontsize=9, color=th["ink"])
    axes[0].set_ylim(-0.6, len(ROWS) - 0.4)
    fig.text(0.995, 0.965, "2020 interval, 90%   ●", color=th["c20"], ha="right", fontsize=9)
    fig.text(0.995, 0.925, "2019 flux and 90% band   ▮", color=th["c19"], ha="right", fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    fig.savefig(OUT / f"fig5_intervals_{name}.png", dpi=150, facecolor=th["bg"])
    plt.close(fig)
print("ok")
