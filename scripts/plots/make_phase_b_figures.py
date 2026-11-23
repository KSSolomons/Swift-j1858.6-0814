#!/usr/bin/env python
"""Phase B summary figures (pn, from the XSPEC fits; RGS, from the SPEX `plot adum` dumps).

Writes products/<obsid>/phase_b/figures/:
  pn_spectra_intervals.png   counts spectra of every interval with its best absorber model
  pn_unfolded_models.png     E F_E of the best models vs the unabsorbed Persistent continuum
  pn_dipping_ladder.png      Dipping: data + M0/M1/M2 and residuals for each
  pn_residuals_best.png      (data-model)/error for each interval's best model
  rgs_intervals.png          RGS1+2 spectra (display-binned) with the pn-frozen models (if dumps exist)

Run with HEASoft initialised (PyXspec). Models come from pn/xspec/**/summary.json and continuum.json.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "xspec_cli"))
import absorber_fit_xspec as A  # noqa: E402
import xspec  # noqa: E402

OBS = "0865600201"
PN = REPO / "products" / OBS / "pn"
OUT = REPO / "products" / OBS / "phase_b" / "figures"
# fixed categorical order (dataviz reference palette); color follows the interval everywhere
COL = {"Persistent": "#2a78d6", "Shallow": "#eb6834", "Dipping_HighFlux": "#1baf7a",
       "Dipping": "#eda100", "Dipping_LowFlux": "#e87ba4", "Eclipse": "#8a8984"}
LABEL = {"Persistent": "Persistent", "Shallow": "Shallow", "Dipping_HighFlux": "Dip, high flux",
         "Dipping": "Dipping (all)", "Dipping_LowFlux": "Dip, low flux", "Eclipse": "Eclipse"}
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"

plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                     "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white"})

CONT = json.loads((PN / "xspec" / "Persistent" / "continuum.json").read_text())
xspec.Plot.device = "/null"
xspec.Plot.xAxis = "keV"


def summary(interval, sub="absorber"):
    return json.loads((PN / "xspec" / interval / sub / "summary.json").read_text())


# interval -> (model, free-norm?, emin)
BEST = {"Persistent": ("CONT", False, 0.7), "Shallow": ("M0", True, 0.7), "Dipping_HighFlux": ("M1", False, 0.7),
        "Dipping": ("M2", False, 0.7), "Dipping_LowFlux": ("M2", False, 1.0)}


def set_model(interval, model, free_norm):
    A.FREE_NORM = free_norm
    if model == "CONT":
        m = xspec.Model(A.EXPR["CONT"])
        vals = {1: A.GAL_NH, 2: CONT["loc_nh"]["value"], 3: CONT["bb_kT"]["value"], 4: CONT["bb_norm"]["value"],
                5: CONT["pow_gamma"]["value"], 6: CONT["pow_norm"]["value"]}
        for i, v in vals.items():
            m(i).values = v
        return m
    r = summary(interval, "absorber_freenorm" if free_norm else "absorber")[model]
    m, ix = A.build(model, CONT)
    for k, i in A.free_params(model, ix).items():
        m(i).values = r[k]["value"]
    return m


def arrays(kind="data"):
    xspec.Plot(kind)
    return (np.array(xspec.Plot.x()), np.array(xspec.Plot.xErr()), np.array(xspec.Plot.y()),
            np.array(xspec.Plot.yErr()), np.array(xspec.Plot.model()))


def load(interval, emin):
    return A.load(PN / "spec", interval, emin, 8.0)


def fig_spectra():
    fig, (ax, axr) = plt.subplots(2, 1, figsize=(8, 7.5), sharex=True, gridspec_kw={"height_ratios": [3, 2]})
    resid = {}
    for iv in ["Persistent", "Shallow", "Dipping_HighFlux", "Dipping", "Dipping_LowFlux", "Eclipse"]:
        if iv == "Eclipse":
            load(iv, 0.7)
            xspec.AllModels.clear()
            m = xspec.Model("powerlaw")  # placeholder so Plot works; only data drawn
            x, xe, y, ye, _ = arrays()
            ax.errorbar(x, y, ye, xe, fmt="none", ecolor=COL[iv], elinewidth=1, label=LABEL[iv])
            continue
        model, fn, emin = BEST[iv]
        load(iv, emin)
        os_cwd = Path.cwd()
        set_model(iv, model, fn)
        x, xe, y, ye, mo = arrays()
        ax.errorbar(x, y, ye, xe, fmt="none", ecolor=COL[iv], elinewidth=1, alpha=0.85)
        ax.plot(x, mo, color=COL[iv], lw=2, label=f"{LABEL[iv]}  ({model if model != 'CONT' else 'continuum'})")
        resid[iv] = (x, (y - mo) / ye)
        del os_cwd
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylabel("counts s$^{-1}$ keV$^{-1}$")
    ax.set_title("pn spectra by interval, with each interval's best absorber model (XSPEC)", color=INK, loc="left")
    ax.legend(fontsize=8.5, loc="lower left")
    for k, (iv, (x, r)) in enumerate(resid.items()):
        axr.plot(x, r + 0 * k, "o", ms=3.5, color=COL[iv], label=LABEL[iv])
    axr.axhline(0, color=INK2, lw=1)
    axr.set_ylabel("(data − model) / σ")
    axr.set_xlabel("energy (keV)")
    axr.set_xticks([0.7, 1, 2, 3, 5, 8])
    axr.set_xticklabels(["0.7", "1", "2", "3", "5", "8"])
    fig.tight_layout()
    fig.savefig(OUT / "pn_spectra_intervals.png", dpi=150)
    plt.close(fig)


def fig_residuals():
    ivs = ["Persistent", "Shallow", "Dipping_HighFlux", "Dipping", "Dipping_LowFlux"]
    fig, axes = plt.subplots(len(ivs), 1, figsize=(8, 9), sharex=True)
    for ax, iv in zip(axes, ivs):
        model, fn, emin = BEST[iv]
        s = load(iv, emin)
        set_model(iv, model, fn)
        x, xe, y, ye, mo = arrays()
        r = (y - mo) / ye
        ax.axhline(0, color=INK2, lw=1)
        ax.errorbar(x, r, np.ones_like(r), xe, fmt="o", ms=3, color=COL[iv], ecolor=COL[iv], elinewidth=0.8)
        st = A.stat_summary(s, xspec.AllModels(1))
        ax.text(0.01, 0.92, f"{LABEL[iv]} — {model if model != 'CONT' else 'continuum'}:  W = {st['stat']:.1f}, "
                f"expected {st['C_expected']:.0f} ± {st['C_expected_rms']:.0f}", transform=ax.transAxes,
                fontsize=8.5, color=INK, va="top")
        ax.set_ylim(-4.5, 4.5)
        ax.set_xscale("log")
        ax.set_xlim(0.65, 8.6)
    axes[-1].set_xlabel("energy (keV)")
    axes[-1].set_xticks([0.7, 1, 2, 3, 5, 8])
    axes[-1].set_xticklabels(["0.7", "1", "2", "3", "5", "8"])
    axes[len(ivs) // 2].set_ylabel("(data − model) / σ")
    fig.suptitle("pn residuals for each interval's best model", x=0.02, ha="left", color=INK)
    fig.tight_layout()
    fig.savefig(OUT / "pn_residuals_best.png", dpi=150)
    plt.close(fig)


def fig_ladder():
    r = summary("Dipping")
    fig, axes = plt.subplots(4, 1, figsize=(8, 9), sharex=True, gridspec_kw={"height_ratios": [2.4, 1, 1, 1]})
    ladder_cols = {"M0": "#6250d6", "M1": "#e34948", "M2": "#008300"}
    names = {"M0": "M0 full-cover neutral", "M1": "M1 partial-cover neutral", "M2": "M2 + ionised layer"}
    s = load("Dipping", 0.7)
    first = True
    for k, mod in enumerate(["M0", "M1", "M2"]):
        set_model("Dipping", mod, False)
        x, xe, y, ye, mo = arrays()
        if first:
            axes[0].errorbar(x, y, ye, xe, fmt="none", ecolor=COL["Dipping"], elinewidth=1, label="Dipping data")
            first = False
        axes[0].plot(x, mo, color=ladder_cols[mod], lw=2, label=f"{names[mod]}  (W = {r[mod]['stat']:.0f})")
        ax = axes[k + 1]
        ax.axhline(0, color=INK2, lw=1)
        ax.plot(x, (y - mo) / ye, "o", ms=3, color=ladder_cols[mod])
        lim = max(4.5, np.nanmax(np.abs((y - mo) / ye)) * 1.1)
        ax.set_ylim(-lim, lim)
        ax.text(0.01, 0.9, names[mod], transform=ax.transAxes, fontsize=8.5, va="top", color=INK)
    set_model("Persistent", "CONT", False)
    x, xe, y, ye, mo = arrays()
    axes[0].plot(x, mo, color=COL["Persistent"], lw=1.5, ls="--", label="Persistent continuum (unchanged source)")
    axes[0].set_xscale("log")
    axes[0].set_yscale("log")
    axes[0].set_ylabel("counts s$^{-1}$ keV$^{-1}$")
    axes[0].legend(fontsize=8.5, loc="lower center")
    axes[0].set_title(f"Dipping: absorber ladder with the source continuum frozen (expected W ≈ "
                      f"{r['M2']['C_expected']:.0f} ± {r['M2']['C_expected_rms']:.0f})", loc="left", color=INK)
    axes[2].set_ylabel("(data − model) / σ")
    axes[-1].set_xlabel("energy (keV)")
    axes[-1].set_xticks([0.7, 1, 2, 3, 5, 8])
    axes[-1].set_xticklabels(["0.7", "1", "2", "3", "5", "8"])
    fig.tight_layout()
    fig.savefig(OUT / "pn_dipping_ladder.png", dpi=150)
    plt.close(fig)
    del s


def fig_unfolded():
    fig, ax = plt.subplots(figsize=(8, 5))
    load("Persistent", 0.7)
    # unabsorbed intrinsic continuum (local absorber removed, Galactic kept)
    m = set_model("Persistent", "CONT", False)
    m(2).values = 0.0
    xspec.Plot.xLog = True
    xspec.Plot("eemodel")
    ys = []

    def band(xx, yy):
        xx, yy = np.array(xx), np.array(yy)
        k = (xx >= 0.7) & (xx <= 8) & (yy > 0)
        ys.append(yy[k])
        return xx[k], yy[k]
    ax.plot(*band(xspec.Plot.x(), xspec.Plot.model()), color=INK2, lw=1.5, ls=":",
            label="intrinsic continuum (no local absorber)")
    for iv in ["Persistent", "Shallow", "Dipping_HighFlux", "Dipping", "Dipping_LowFlux"]:
        model, fn, emin = BEST[iv]
        load(iv, 0.7)
        set_model(iv, model, fn)
        xspec.Plot("eemodel")
        ax.plot(*band(xspec.Plot.x(), xspec.Plot.model()), color=COL[iv], lw=2, label=LABEL[iv])
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.7, 8)
    allv = np.concatenate(ys)
    ax.set_ylim(allv.min() * 0.7, allv.max() * 1.4)
    ax.set_xlabel("energy (keV)")
    ax.set_ylabel("E F$_E$  (keV$^2$ ph cm$^{-2}$ s$^{-1}$ keV$^{-1}$)")
    ax.set_xticks([0.7, 1, 2, 3, 5, 8])
    ax.set_xticklabels(["0.7", "1", "2", "3", "5", "8"])
    ax.set_title("Best-fit models: the same source behind more and patchier absorption", loc="left", color=INK)
    ax.legend(fontsize=8.5, loc="lower right")
    fig.tight_layout()
    fig.savefig(OUT / "pn_unfolded_models.png", dpi=150)
    plt.close(fig)


def read_adum(path):
    blocks = [[]]
    for ln in open(path):
        t = ln.split()
        if not t or t[0] in ("READ", "SKIP", "!"):
            continue
        if t[0].upper() == "NO":
            if blocks[-1]:
                blocks.append([])
            continue
        try:
            blocks[-1].append([float(v) for v in t])
        except ValueError:
            pass
    return [np.array(b) for b in blocks if len(b)]


def fig_rgs():
    rgs = REPO / "products" / OBS / "rgs" / "spex"
    runs = [("Persistent", rgs / "pnfrozen_nhfree" / "resid" / "rgs_data.qdp"),
            ("Shallow", rgs / "Shallow" / "absorber" / "pnM0_freenorm" / "rgs_data.qdp"),
            ("Dipping_HighFlux", rgs / "HighFlux" / "absorber" / "pnM1_wstat" / "rgs_data.qdp"),
            ("Dipping", rgs / "Dipping" / "absorber" / "pnM2" / "rgs_data.qdp")]
    runs = [(iv, p) for iv, p in runs if p.exists()]
    if not runs:
        print("no RGS dumps yet")
        return
    fig, axes = plt.subplots(len(runs), 1, figsize=(9, 2.6 * len(runs)), sharex=True)
    axes = np.atleast_1d(axes)
    edges = np.arange(7, 28.01, 0.25)
    for ax, (iv, p) in zip(axes, runs):
        for k, b in enumerate(read_adum(p)[:2]):
            x, w, d, e, mo = b[:, 0], 2 * b[:, 1], b[:, 3], b[:, 4], b[:, 6]
            ok = (w >= 0.015) & (w <= 0.3)  # drop mask-edge slivers and bins spanning dead-CCD gaps
            c, D, E, M = [], [], [], []
            for lo, hi in zip(edges[:-1], edges[1:]):
                s = ok & (x >= lo) & (x < hi)
                if s.sum() == 0:
                    c.append(0.5 * (lo + hi))
                    D.append(np.nan)
                    E.append(np.nan)
                    M.append(np.nan)
                    continue
                ww = w[s].sum()
                c.append(0.5 * (lo + hi))
                D.append((d[s] * w[s]).sum() / ww)
                E.append(np.sqrt(((e[s] * w[s]) ** 2).sum()) / ww)
                M.append((mo[s] * w[s]).sum() / ww)
            c, D, E, M = map(np.array, (c, D, E, M))
            shade = COL[iv] if k == 0 else INK2
            ax.errorbar(c, D, E, 0.125, fmt="none", ecolor=shade, elinewidth=0.9, alpha=0.9,
                        label=f"RGS{k + 1} data")
            ax.step(c, M, where="mid", color=shade, lw=1.6, label=f"RGS{k + 1} model")
        what = "pn continuum frozen" if iv == "Persistent" else "pn continuum + pn absorber frozen"
        ax.text(0.01, 0.92, f"{LABEL[iv]} — {what}; local N$_H$ and scale free",
                transform=ax.transAxes, fontsize=8.5, va="top", color=INK)
        ax.set_ylabel("counts s$^{-1}$ Å$^{-1}$")
        ax.set_ylim(bottom=0)
    axes[0].legend(fontsize=7.5, ncol=4, loc="upper right")
    axes[-1].set_xlabel("wavelength (Å)   — binned to 0.25 Å for display; fits use optimal binning")
    fig.suptitle("RGS order-1 spectra with the pn-derived models (SPEX)", x=0.02, ha="left", color=INK)
    fig.tight_layout()
    fig.savefig(OUT / "rgs_intervals.png", dpi=150)
    plt.close(fig)


def fig_rgs_joint():
    """Joint Persistent+Shallow RGS fit: data/model per interval in 0.5 A bins (instrument norms applied)."""
    p = REPO / "products" / OBS / "rgs" / "spex" / "joint_Persistent_Shallow" / "baseline" / "rgs_data.qdp"
    if not p.exists():
        print("no joint dump yet")
        return
    blocks = read_adum(p)
    names = [("Persistent", "RGS1"), ("Persistent", "RGS2"), ("Shallow", "RGS1"), ("Shallow", "RGS2")]
    fig, axes = plt.subplots(2, 1, figsize=(9, 6), sharex=True)
    edges = np.arange(7, 28.01, 0.5)
    for b, (iv, inst) in zip(blocks[:4], names):
        ax = axes[0 if iv == "Persistent" else 1]
        x, w, d, e, mo = b[:, 0], 2 * b[:, 1], b[:, 3], b[:, 4], b[:, 6]
        ok = (w >= 0.015) & (w <= 0.3)
        c, R, E = [], [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            s = ok & (x >= lo) & (x < hi)
            M = (mo[s] * w[s]).sum()
            if s.sum() == 0 or M <= 0:
                continue
            c.append(0.5 * (lo + hi))
            R.append((d[s] * w[s]).sum() / M)
            E.append(np.sqrt(((e[s] * w[s]) ** 2).sum()) / M)
        shade = COL[iv] if inst == "RGS1" else INK2
        ax.errorbar(np.array(c) + (0.06 if inst == "RGS2" else -0.06), R, E, 0.25, fmt="o", ms=3.5,
                    color=shade, ecolor=shade, elinewidth=0.9, label=inst)
    for ax, iv in zip(axes, ["Persistent", "Shallow"]):
        ax.axhline(1, color=INK2, lw=1)
        ax.set_ylim(0.4, 1.8)
        ax.set_ylabel("data / model")
        ax.text(0.01, 0.92, f"{LABEL[iv]} (own normalisation)", transform=ax.transAxes, fontsize=9, va="top", color=INK)
        ax.legend(fontsize=8, loc="upper right", ncol=2)
    axes[-1].set_xlabel("wavelength (Å)   — 0.5 Å bins for display")
    fig.suptitle("Joint RGS fit, Persistent + Shallow, one shared model (C = 1234.9, expected 1202 ± 50)",
                 x=0.02, ha="left", color=INK)
    fig.tight_layout()
    fig.savefig(OUT / "rgs_joint_ratio.png", dpi=150)
    plt.close(fig)


LINES_A = {"Mg XII": 8.42, "Mg XI": 9.17, "Ne X Lyb": 10.24, "Ne X": 12.13, "Ne IX": 13.45, "Fe XVII": 15.01,
           "Fe XVII ": 16.78, "Fe XVII  ": 17.05, "O VIII": 18.97, "O VII": 21.60, "N VII": 24.78}


def fig_scan():
    """Signed Delta C of the RGS line scan (emission up, absorption down) for each width."""
    sdir = REPO / "products" / OBS / "rgs" / "spex" / "joint_Persistent_Shallow" / "scan"
    files = sorted(sdir.glob("scan_*kms.csv"), key=lambda f: int(f.stem.split("_")[1][:-3]))
    if not files:
        print("no scan yet")
        return
    mask = (sdir.parent / "baseline" / "mask.com").read_text().splitlines()
    rng = {1: [], 2: []}
    for ln in mask:
        m = __import__("re").match(r"ign ins (\d+) reg 1 ([0-9.]+):([0-9.]+) unit a", ln)
        if m and int(m.group(1)) <= 2:
            rng[int(m.group(1))].append((float(m.group(2)), float(m.group(3))))
    fig, axes = plt.subplots(len(files), 1, figsize=(10, 2.7 * len(files)), sharex=True)
    axes = np.atleast_1d(axes)
    wcol = {100: "#2a78d6", 1000: "#eb6834", 3000: "#1baf7a"}
    for ax, f in zip(axes, files):
        v = int(f.stem.split("_")[1][:-3])
        d = np.genfromtxt(f, delimiter=",", names=True, dtype=None, encoding=None)
        sgn = np.where(d["sign"] == "em", 1, -1) * np.clip(d["dC"], 0, None)
        for lo, hi in [(a, b) for a, b in rng[1] if b - a > 0.15 and a < 28 and b > 7]:
            ax.axvspan(max(lo, 7), min(hi, 28), ymin=0.5, ymax=1, color="#2a78d6", alpha=0.06, lw=0)
        for lo, hi in [(a, b) for a, b in rng[2] if b - a > 0.15 and a < 28 and b > 7]:
            ax.axvspan(max(lo, 7), min(hi, 28), ymin=0, ymax=0.5, color=INK2, alpha=0.06, lw=0)
        ax.plot(d["lambda_A"], sgn, color=wcol.get(v, INK), lw=1.1)
        edge = d["near_mask_edge"] == 1
        ax.plot(d["lambda_A"][edge], sgn[edge], ".", ms=2.5, color=INK2, label="within 0.05 Å of a mask edge")
        for y in (9, -9):
            ax.axhline(y, color=INK2, lw=0.8, ls="--")
        ax.axhline(0, color=INK2, lw=0.8)
        lim = max(12, np.nanmax(np.abs(sgn)) * 1.15)
        ax.set_ylim(-lim, lim)
        for name, lam in LINES_A.items():
            ax.axvline(lam, color=INK2, lw=0.5, ls=":")
            if ax is axes[0]:
                ax.text(lam, lim * 1.02, name.strip(), rotation=90, fontsize=7, ha="center", va="bottom", color=INK2)
        ax.text(0.005, 0.95, f"FWHM {v} km/s" + (" (unresolved)" if v <= 100 else ""), transform=ax.transAxes,
                fontsize=9, va="top", color=INK)
        ax.set_ylabel("± ΔC")
    axes[0].legend(fontsize=7.5, loc="lower right")
    axes[-1].set_xlabel("wavelength (Å, observed)   — dashed: ΔC = 9 (local 3σ; NOT global significance)")
    fig.suptitle("RGS blind line scan, Persistent + Shallow joint baseline: emission up, absorption down",
                 x=0.02, ha="left", color=INK, y=1.0)
    fig.tight_layout()
    fig.savefig(OUT / "rgs_line_scan.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    xspec.Xset.chatter = 0
    which = sys.argv[1:] or ["spectra", "residuals", "ladder", "unfolded", "rgs", "rgs_joint", "scan"]
    for w in which:
        {"spectra": fig_spectra, "residuals": fig_residuals, "ladder": fig_ladder,
         "unfolded": fig_unfolded, "rgs": fig_rgs, "rgs_joint": fig_rgs_joint, "scan": fig_scan}[w]()
        print("done", w, flush=True)


if __name__ == "__main__":
    main()
