#!/usr/bin/env python
"""Phase C figures from the free-continuum-shape RGS products (no SPEX/XSPEC needed; run in the spex env).

  rgs_targeted_windows.png : signed Delta C vs velocity for each section-1 line (FWHM 100 and 1000 km/s), with the
                             99% noise level of that line's window from the simulations; last panel: the joint
                             2019-set test (all five lines at one velocity).
  comparison_2019.png      : 2020 line fluxes (90%) at the 2019 velocities vs Buisson et al. 2020.
Outputs to products/<obs>/phase_b/figures/.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
SH = REPO / "products" / "0865600201" / "rgs" / "spex" / "joint_Persistent_Shallow" / "fast" / "shape"
TG = SH / "targeted"
OUT = REPO / "products" / "0865600201" / "phase_b" / "figures"
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
C1, C2 = "#2a78d6", "#eb6834"          # reference palette slots 1-2 (same as the Phase B figures)
LINES = [("N VII Lya", 24.78), ("O VII r", 21.60), ("O VII i", 21.80), ("O VII f", 22.10), ("O VIII Lya", 18.97),
         ("Fe XVII 17.05", 17.05), ("Fe XVII 15.01", 15.01), ("Ne IX r", 13.45), ("Ne X Lya", 12.13),
         ("Mg XI r", 9.17), ("Mg XII Lya", 8.42)]
PRETTY = {"N VII Lya": "N VII Lyα", "O VIII Lya": "O VIII Lyα", "Ne X Lya": "Ne X Lyα", "Mg XII Lya": "Mg XII Lyα"}


def style(ax):
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)


def load_sims():
    sims = []
    for f in sorted(TG.glob("sims_seed*_n*.json")):
        sims += json.loads(f.read_text())
    return sims


def fig_windows():
    sims = load_sims()
    fig, axes = plt.subplots(4, 3, figsize=(11, 10.5), sharex=True)
    for ax, (name, lam) in zip(axes.flat, LINES):
        style(ax)
        d = np.genfromtxt(TG / f"window_{name.replace(' ', '_')}.csv", delimiter=",", names=True)
        for w, col in ((100, C1), (1000, C2)):
            m = d["fwhm_kms"] == w
            ax.plot(d["v_kms"][m], np.sign(d["amp"][m]) * d["dC"][m], color=col, lw=1.6,
                    label=f"FWHM {w} km/s")
        for sg, s in (("em", 1), ("abs", -1)):
            q = np.percentile([x[f"{name}|{sg}"] for x in sims], 99)
            ax.axhline(s * q, color=INK2, lw=0.9, ls="--")
        ax.axhline(0, color=INK2, lw=0.8)
        ax.set_title(f"{PRETTY.get(name, name)}  {lam:.2f} Å", fontsize=9.5, color=INK, loc="left")
        ax.set_ylim(-11, 11)
    ax = axes.flat[len(LINES)]
    style(ax)
    for w, col in ((100, C1), (1000, C2)):
        d = np.genfromtxt(TG / f"joint2019_{w}kms.csv", delimiter=",", names=True)
        ax.plot(d["v_kms"], d["dC"], color=col, lw=1.6)
    q = np.percentile([x["joint|max"] for x in sims], 99)
    ax.axhline(q, color=INK2, lw=0.9, ls="--")
    ax.set_title("2019 set together (N VII, O VII ×3, O VIII)", fontsize=9.5, color=INK, loc="left")
    ax.set_ylim(0, max(q * 1.1, 14))
    for ax in axes[-1]:
        ax.set_xlabel("velocity (km/s, + = redshift)", fontsize=8.5, color=INK2)
    for ax in axes[:, 0]:
        ax.set_ylabel("± ΔC (emission up)", fontsize=8.5, color=INK2)
    axes.flat[0].legend(fontsize=8, frameon=False, loc="lower left")
    fig.suptitle(f"Targeted velocity windows, continuum shape free. Dashed: 99% of the noise-only maximum for that "
                 f"window ({len(sims)} simulations)", x=0.02, ha="left", fontsize=10.5, color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(OUT / "rgs_targeted_windows.png", dpi=150)
    plt.close(fig)


def fig_2019():
    rows = json.loads((SH / "comparison_2019.json").read_text())
    want = ["N VII Lya", "O VIII Lya", "O VII f", "O VII i", "O VII r", "O VII r+i+f (equal)"]
    ref = {"N VII Lya": (9, 4, 5), "O VIII Lya": (8, 7, 10), "O VII": (13, 8, 9)}
    sel = {r["line"]: r for r in rows if r["fwhm_kms"] == 100 and r["v_kms"] != 0}
    fig, ax = plt.subplots(figsize=(8, 4.2))
    style(ax)
    for i, nm in enumerate(want):
        r = sel[nm]
        y = len(want) - 1 - i
        f, lo, hi = r["flux_1e-6"], r["lo90_1e-6"], r["hi90_1e-6"]
        ax.errorbar(f, y + 0.12, xerr=[[f - lo], [hi - f]], fmt="o", ms=7, color=C1, ecolor=C1, elinewidth=2,
                    capsize=0, label="2020 (this observation)" if i == 0 else None)
        rf, rlo, rhi = ref["O VII" if nm.startswith("O VII ") else nm]     # trailing space: not O VIII
        ax.errorbar(rf, y - 0.12, xerr=[[rlo], [rhi]], fmt="s", ms=7, color=C2, ecolor=C2, elinewidth=2, capsize=0,
                    label="2019 (Buisson et al. 2020)" if i == 0 else None)
        z = r["tension_z"]
        ax.text(37, y, f"z = {z + 0.0:+.1f}" if abs(z) >= 0.05 else "z = 0.0", va="center", fontsize=8.5, color=INK2)
    ax.axvline(0, color=INK2, lw=0.8)
    ax.set_yticks(range(len(want)))
    ax.set_yticklabels([PRETTY.get(n, n).replace(" (equal)", ", equal") for n in want[::-1]], fontsize=9, color=INK)
    ax.set_xlim(-22, 44)
    ax.set_xlabel("line photon flux (10⁻⁶ ph cm⁻² s⁻¹), 90% intervals; at the 2019 velocity, FWHM 100 km/s",
                  fontsize=8.5, color=INK2)
    ax.set_title("2019 RGS emission lines vs the 2020 spectrum\n(2019 O VII is one value, compared with each "
                 "triplet member; z = 2019 − 2020 tension)", fontsize=10, color=INK, loc="left")
    ax.legend(fontsize=8.5, frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(OUT / "comparison_2019.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    fig_windows()
    fig_2019()
    print("wrote", OUT / "rgs_targeted_windows.png", OUT / "comparison_2019.png")
