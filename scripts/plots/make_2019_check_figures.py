#!/usr/bin/env python
"""Figures for the 2019 line-recovery check (scripts/spex_cli/rgs_2019_check.py), light and dark versions.

  fig1_residual_flux   continuum-subtracted RGS spectrum in line-flux units, 2019 vs 2020, 18.5-25.5 A
  fig2_blind_scan      signed blind-scan Delta C (100 km/s), 2019 vs 2020, with the 99% noise maximum
  fig3_line_fluxes     line fluxes with 90% intervals: Buisson+2020, this work 2019, this work 2020
  fig4_sensitivity     Delta C a 1e-5 ph/cm2/s unresolved line would give, per wavelength, each epoch

Residual flux (fig1): in each 0.1 A bin, (data - background - continuum model) counts summed over all RGS spectra
of an epoch, divided by the counts a 1 ph/cm2/s unresolved line at the bin centre puts in that bin (same spectra;
absorber transmission included, so fluxes are absorber-corrected like the fitted line fluxes). Masked channels are
absent from both sums. Errors: sqrt(total counts) / same divisor.
Output: products/2019_joint/figures/<name>_{light,dark}.png
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import sparse

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "spex_cli"))
import fast_line_scan as F  # noqa: E402
import rgs_2019_check as R  # noqa: E402

OUT = REPO / "products" / "2019_joint" / "figures"
J20 = REPO / "products" / "0865600201" / "rgs" / "spex" / "joint_Persistent_Shallow"
THEMES = {
    "light": dict(bg="#ffffff", ink="#191919", ink2="#666666", grid="#e6e6e6", c19="#257de0", c20="#f47230",
                  ref="#8a8a8a", shade="#f1f1f1"),
    "dark": dict(bg="#191919", ink="#efefef", ink2="#9c9c9c", grid="#333333", c19="#338ced", c20="#e76624",
                 ref="#9c9c9c", shade="#242424"),
}
C = F.C_KMS
LINES = [("O VIII", 18.97 * (1 + 400 / C)), ("O VII r", 21.60 * (1 + 450 / C)), ("O VII i", 21.80 * (1 + 450 / C)),
         ("O VII f", 22.10 * (1 + 450 / C)), ("N VII", 24.78 * (1 + 650 / C))]


def chan_template(p, t_e, t_val, lam, v=100.0):
    """Counts per used channel for a 1 ph m^-2 s^-1 Gaussian line at lam (as Setup.templates, unbinned)."""
    e0 = F.HC / lam
    sig = max(e0 * v / C / 2.3548, 1e-9)
    frac = F.ndtr((p["eg2"] - e0) / sig) - F.ndtr((p["eg1"] - e0) / sig)
    frac[frac < 1e-12] = 0.0
    frac = frac * np.interp(0.5 * (p["eg1"] + p["eg2"]), t_e, t_val)
    return (sparse.csr_matrix(frac[None, :]) @ p["R"]).toarray().ravel() * p["exp"] * p["insnorm"]


def residual_flux(S, lo=18.5, hi=25.5, step=0.1):
    edges = np.arange(lo, hi + step / 2, step)
    num = np.zeros(len(edges) - 1)
    cnt = np.zeros_like(num)
    den = np.zeros_like(num)
    for p in S.parts:
        lamc = p["chan_lam"]
        resid = p["n"] - p["b"] - p["mu"]
        for j in range(len(num)):
            m = (lamc >= edges[j]) & (lamc < edges[j + 1])
            if not m.any():
                continue
            t = chan_template(p, S.t_e, S.t_val, 0.5 * (edges[j] + edges[j + 1]))
            num[j] += resid[m].sum()
            cnt[j] += p["n"][m].sum()
            den[j] += t[m].sum()
    ok = den > 0.05 * np.nanmax(den)
    f = np.where(ok, num / np.where(ok, den, 1), np.nan) * 1e2       # ph m^-2 s^-1 -> 1e-6 ph cm^-2 s^-1
    e = np.where(ok, np.sqrt(cnt) / np.where(ok, den, 1), np.nan) * 1e2
    return 0.5 * (edges[:-1] + edges[1:]), f, e


def sensitivity(S, lams, flux=10.0):
    """Expected Delta C ~ (F / sigma_F)^2 for an unresolved line of `flux` (1e-6 ph/cm2/s); sigma_F from the
    Fisher information sum(t^2 / mu) of the binned template on the baseline model."""
    T = S.templates(lams, 100)
    info = np.sum(T ** 2 / np.maximum(S.mu_bin, 1e-30)[None, :], axis=1)
    return (flux * 1e-2) ** 2 * info


def style(ax, th):
    ax.set_facecolor(th["bg"])
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(th["grid"])
    ax.tick_params(colors=th["ink2"], labelsize=9)
    ax.yaxis.grid(True, color=th["grid"], lw=0.6)
    ax.set_axisbelow(True)


def load_sims_2019():
    sims = []
    for d in (R.J / "fast", Path.home() / "swift_runs" / "2019_sims"):
        for f in sorted(d.glob("sims_seed*_n*.json")):
            sims += json.loads(f.read_text())
        if sims:
            break
    return sims


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    S19 = R.setup()
    S20 = F.Setup()
    x19, f19, e19 = residual_flux(S19)
    x20, f20, e20 = residual_flux(S20)
    scan19 = np.genfromtxt(R.J / "fast" / "fast_scan_100kms.csv", delimiter=",", names=True, dtype=None, encoding=None)
    scan20 = np.genfromtxt(J20 / "fast" / "fast_scan_100kms.csv", delimiter=",", names=True)
    sims19 = load_sims_2019()
    sims20 = []
    for f in sorted((J20 / "fast" / "shape").glob("sims_seed*_n*.json")):
        sims20 += json.loads(f.read_text())
    q19 = {s: np.percentile([x[f"100_{s}"][0] for x in sims19], 99) for s in ("em", "abs")} if sims19 else None
    q20 = {s: np.percentile([x[f"100_{s}"][0] for x in sims20], 99) for s in ("em", "abs")}
    b = {r["line"]: r for r in json.loads((R.J / "fast" / "buisson_lines.json").read_text())}
    c20 = {(r["line"], r["v_kms"]): r for r in json.loads((J20 / "fast" / "shape" / "comparison_2019.json").read_text())
           if r["fwhm_kms"] == 100}
    lam_s = np.round(np.arange(7.05, 28.0, 0.05), 3)
    sens19, sens20 = sensitivity(S19, lam_s), sensitivity(S20, lam_s)
    meta = {"n_sims_2019": len(sims19), "n_sims_2020": len(sims20), "q99_2019": q19, "q99_2020": q20}

    for name, th in THEMES.items():
        plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": th["ink"], "axes.labelcolor": th["ink2"]})

        # ---- fig 1: residual flux spectrum, 2019 vs 2020
        fig, axes = plt.subplots(2, 1, figsize=(10, 5.6), sharex=True, facecolor=th["bg"])
        for ax, x, f, e, col, lab in ((axes[0], x19, f19, e19, th["c19"], "2019 (0831791201 + 0831791701, 103 ks)"),
                                      (axes[1], x20, f20, e20, th["c20"], "2020 (0865600201 Persistent + Shallow)")):
            style(ax, th)
            ax.axhline(0, color=th["ink2"], lw=0.8)
            ax.step(x, f, where="mid", color=col, lw=1.6)
            ax.fill_between(x, f - e, f + e, step="mid", color=col, alpha=0.18, lw=0)
            for nm, l in LINES:
                ax.axvline(l, color=th["ref"], lw=0.8, ls=(0, (3, 3)))
            ax.set_ylim(-28, 48)
            ax.set_title(lab, loc="left", fontsize=10, color=th["ink"], pad=4)
            ax.set_ylabel("line flux per 0.1 Å bin\n(10⁻⁶ ph cm⁻² s⁻¹)", fontsize=9)
        for nm, l in LINES:
            axes[0].text(l - 0.03, 46, nm, rotation=90, ha="right", va="top", fontsize=8.5, color=th["ink2"])
        axes[1].set_xlabel("wavelength (Å)", fontsize=9)
        axes[1].set_xlim(18.5, 25.5)
        fig.tight_layout()
        fig.savefig(OUT / f"fig1_residual_flux_{name}.png", dpi=150, facecolor=th["bg"])
        plt.close(fig)

        # ---- fig 2: blind scan, signed Delta C
        fig, axes = plt.subplots(2, 1, figsize=(10, 5.2), sharex=True, facecolor=th["bg"])
        for ax, lam, dc, amp, col, q, lab in (
                (axes[0], scan19["lambda_A"], scan19["dC"], scan19["amp"], th["c19"], q19, "2019"),
                (axes[1], scan20["lambda_A"], scan20["dC"], scan20["amp"], th["c20"], q20, "2020")):
            style(ax, th)
            sdc = np.sign(amp) * dc
            ax.plot(lam, sdc, color=col, lw=1.0)
            if q:
                ax.axhline(q["em"], color=th["ink2"], lw=0.9, ls=(0, (4, 3)))
                ax.axhline(-q["abs"], color=th["ink2"], lw=0.9, ls=(0, (4, 3)))
                ax.text(7.2, q["em"] + 1.5, "99% of noise-only scan maxima", ha="left", fontsize=8.5, color=th["ink2"])
            ax.axhline(0, color=th["ink2"], lw=0.6)
            ax.set_ylim(-20, 60)
            ax.set_title(lab, loc="left", fontsize=10, color=th["ink"], pad=4)
            ax.set_ylabel("±ΔC (emission up)", fontsize=9)
        for nm, l in (("O VII i", 21.83), ("N VII", 24.84), ("O VIII", 19.0)):
            w = np.abs(scan19["lambda_A"] - l) < 0.1
            k = np.where(w)[0][np.argmax(scan19["dC"][w])]
            axes[0].text(scan19["lambda_A"][k] - 0.15, scan19["dC"][k], nm, ha="right", va="center", fontsize=8.5,
                         color=th["ink"])
        axes[1].set_xlabel("wavelength (Å)", fontsize=9)
        axes[1].set_xlim(7, 28)
        fig.tight_layout()
        fig.savefig(OUT / f"fig2_blind_scan_{name}.png", dpi=150, facecolor=th["bg"])
        plt.close(fig)

        # ---- fig 3: line fluxes
        rows = [("N VII Lyα", "N VII Lya", ("N VII Lya", 650.0), (9, 4, 5)),
                ("O VIII Lyα", "O VIII Lya", ("O VIII Lya", 400.0), (8, 7, 10)),
                ("O VII r", "O VII r", ("O VII r", 450.0), None),
                ("O VII i", "O VII i", ("O VII i", 450.0), None),
                ("O VII f", "O VII f", ("O VII f", 450.0), None),
                ("O VII r+i+f", "O VII r+i+f (equal)", ("O VII r+i+f (equal)", 450.0), (13, 8, 9))]
        fig, ax = plt.subplots(figsize=(10, 4.6), facecolor=th["bg"])
        style(ax, th)
        ax.yaxis.grid(False)
        ax.xaxis.grid(True, color=th["grid"], lw=0.6)
        ax.axvline(0, color=th["ink2"], lw=0.8)
        for i, (lab, k19, k20, bu) in enumerate(rows):
            y = len(rows) - 1 - i
            r19 = next(r for r in b.values() if False) if False else None
            r19 = [r for r in json.loads((R.J / "fast" / "buisson_lines.json").read_text())
                   if r["line"] == k19 and r["fwhm_kms"] == 100 and r["v_kms"] != 0.0][0]
            r20 = c20[k20]
            for dy, (v, lo, hi), col, mk in (
                    (+0.22, (r19["flux_1e-6"], r19["lo90_1e-6"], r19["hi90_1e-6"]), th["c19"], "o"),
                    (-0.22, (r20["flux_1e-6"], r20["lo90_1e-6"], r20["hi90_1e-6"]), th["c20"], "o")):
                ax.plot([lo, hi], [y + dy] * 2, color=col, lw=2.2, solid_capstyle="round")
                ax.plot(v, y + dy, mk, color=col, ms=8, mec=th["bg"], mew=2)
            if bu:
                v, lo, hi = bu
                ax.plot([v - lo, v + hi], [y] * 2, color=th["ref"], lw=2.2, solid_capstyle="round")
                ax.plot(v, y, "D", color=th["ref"], ms=7, mec=th["bg"], mew=2)
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels([r[0] for r in rows[::-1]], fontsize=10, color=th["ink"])
        ax.set_xlabel("line flux, absorber-corrected (10⁻⁶ ph cm⁻² s⁻¹), 90% intervals", fontsize=9)
        ax.plot([], [], "o", color=th["c19"], label="2019, this work")
        ax.plot([], [], "D", color=th["ref"], label="2019, Buisson et al. 2020")
        ax.plot([], [], "o", color=th["c20"], label="2020, this work")
        ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3, frameon=False, fontsize=9, labelcolor=th["ink"])
        ax.set_ylim(-0.6, len(rows) - 0.4)
        fig.tight_layout()
        fig.savefig(OUT / f"fig3_line_fluxes_{name}.png", dpi=150, facecolor=th["bg"])
        plt.close(fig)

        # ---- fig 4: sensitivity
        fig, ax = plt.subplots(figsize=(10, 3.6), facecolor=th["bg"])
        style(ax, th)
        for s, col, lab in ((sens19, th["c19"], "2019"), (sens20, th["c20"], "2020")):
            ss = np.where(s > 0.05, s, np.nan)
            ax.plot(lam_s, ss, color=col, lw=1.6)
            k = np.nanargmax(np.where(lam_s < 27, ss, np.nan))
            ax.text(27.95, ss[np.where(np.isfinite(ss))[0][-1]], lab, color=th["ink"], fontsize=9, va="center")
        for nm, l in LINES:
            ax.axvline(l, color=th["ref"], lw=0.8, ls=(0, (3, 3)))
        ax.set_yscale("log")
        ax.set_xlim(7, 28.9)
        ax.set_ylabel("expected ΔC for a\n10⁻⁵ ph cm⁻² s⁻¹ line", fontsize=9)
        ax.set_xlabel("wavelength (Å)", fontsize=9)
        fig.tight_layout()
        fig.savefig(OUT / f"fig4_sensitivity_{name}.png", dpi=150, facecolor=th["bg"])
        plt.close(fig)

    at = {l: (float(np.interp(l, lam_s, sens19)), float(np.interp(l, lam_s, sens20))) for _, l in LINES}
    meta["sensitivity_at_lines_dC_for_1e-5"] = {nm: at[l] for nm, l in LINES}
    (OUT / "figures_meta.json").write_text(json.dumps(meta, indent=1))
    print(json.dumps(meta, indent=1))


if __name__ == "__main__":
    main()
