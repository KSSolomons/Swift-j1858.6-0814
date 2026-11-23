#!/usr/bin/env python
"""Compare rgsproc MODEL background (MBSPEC) with the LOCAL background (BGSPEC), both expressed as
expected counts in the SOURCE extraction region, per wavelength band.

Also compares both with the observed source-region counts at long wavelengths (>30 A), where the
source contributes little: there, observed counts ~ true background, which tests normalisation.

Input: products/<obsid>/rgs/bkgmodel_test/<interval>/ (from rgs_model_bkg_test.sh).
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits

REPO = Path(__file__).resolve().parents[2]
HC = 12.398419843
BANDS = [(7, 10), (10, 15), (15, 20), (20, 25), (25, 28), (28, 30), (30, 33), (33, 36)]


def col(d, name, default=None):
    return np.asarray(d[name], float) if name in d.columns.names else default


def load(dirp, obsid, inst, order):
    stem = "R1S004" if inst == 1 else "R2S005"
    src = fits.open(dirp / f"P{obsid}{stem}SRSPEC{order}001.FIT")["SPECTRUM"]
    bkg = fits.open(dirp / f"P{obsid}{stem}BGSPEC{order}001.FIT")["SPECTRUM"]
    mod = fits.open(dirp / f"P{obsid}{stem}MBSPEC{order}000.FIT")["SPECTRUM"]
    # test runs stop at the spectra stage: take the channel grid from the production RMF
    rmf = dirp.parent.parent / "time_intervals" / dirp.name / f"rgs{inst}_o{order}_{dirp.name}.rmf"
    rsp = fits.open(rmf)["EBOUNDS"].data
    lam = HC / (0.5 * (rsp["E_MIN"] + rsp["E_MAX"]))
    s = col(src.data, "COUNTS")
    q = col(src.data, "QUALITY", np.zeros_like(s))
    ss = col(src.data, "BACKSCAL", np.ones_like(s) * (src.header.get("BACKSCAL") or 1))
    b = col(bkg.data, "COUNTS")
    bs = col(bkg.data, "BACKSCAL", np.ones_like(s) * (bkg.header.get("BACKSCAL") or 1))
    local = np.where(bs > 0, b * ss / np.where(bs > 0, bs, 1), 0) * src.header["EXPOSURE"] / bkg.header["EXPOSURE"]
    # model background: COUNTS or RATE; scale by its own BACKSCAL/EXPOSURE to the source region
    mc = col(mod.data, "COUNTS")
    if mc is None:
        mc = col(mod.data, "RATE") * (mod.header.get("EXPOSURE") or src.header["EXPOSURE"])
    ms = col(mod.data, "BACKSCAL", np.ones_like(s) * (mod.header.get("BACKSCAL") or 1))
    mexp = mod.header.get("EXPOSURE") or src.header["EXPOSURE"]
    model = np.where(ms > 0, mc * ss / np.where(ms > 0, ms, 1), 0) * src.header["EXPOSURE"] / mexp
    meta = {"src_exp": src.header["EXPOSURE"], "mod_exp": mexp, "mod_cols": mod.data.columns.names,
            "mod_backscal_median": float(np.median(ms[ms > 0])) if (ms > 0).any() else None,
            "src_backscal_median": float(np.median(ss[ss > 0]))}
    return lam, s, q, local, model, b, meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--obsid", default="0865600201")
    ap.add_argument("--intervals", default="Full,Persistent")
    args = ap.parse_args()
    base = REPO / "products" / args.obsid / "rgs" / "bkgmodel_test"
    fig, axes = plt.subplots(2, 2, figsize=(14, 8), sharex=True)
    for row, name in enumerate(args.intervals.split(",")):
        d = base / name
        for inst in (1, 2):
            lam, s, q, local, model, braw, meta = load(d, args.obsid, inst, 1)
            g = q == 0
            print(f"\n{name} RGS{inst}  (model columns {meta['mod_cols']}, exp src {meta['src_exp']:.0f} / model {meta['mod_exp']:.0f})")
            print(f"  {'band A':>9s} {'src cts':>8s} {'local bkg':>10s} {'model bkg':>10s} {'model/local':>11s} {'(src-model)/src':>15s}")
            for lo, hi in BANDS:
                m = g & (lam >= lo) & (lam < hi)
                S, L, M, B = s[m].sum(), local[m].sum(), model[m].sum(), braw[m].sum()
                err = L / np.sqrt(max(B, 1))
                print(f"  {lo:4.0f}-{hi:<4.0f} {S:8.0f} {L:7.1f}±{err:<5.1f} {M:9.1f} {M / L if L else np.nan:11.2f} {(S - M) / S if S else np.nan:15.2f}")
            m = g & (lam >= 30) & (lam < 36)
            S, L, M = s[m].sum(), local[m].sum(), model[m].sum()
            print(f"  >30 A: observed {S:.0f} counts vs model bkg {M:.1f} ({(S - M) / np.sqrt(S):+.1f} sigma) vs local bkg {L:.1f} ({(S - L) / np.sqrt(S):+.1f} sigma)")
            ax = axes[row, inst - 1]
            o = np.argsort(lam)
            k = 40  # smooth over 40 channels for display
            sm = lambda x: np.convolve(np.where(g, x, 0)[o], np.ones(k), "same")  # noqa: E731
            ax.step(lam[o], sm(s), where="mid", color="k", lw=0.7, label="source region (total)")
            ax.step(lam[o], sm(local), where="mid", color="tab:blue", lw=0.8, label="local bkg (scaled)")
            ax.step(lam[o], sm(model), where="mid", color="tab:red", lw=1.0, label="model bkg")
            ax.set_title(f"{name} RGS{inst} order 1 (counts per {k} channels)")
            ax.set_xlim(6, 38)
            if row == 1:
                ax.set_xlabel("wavelength (A)")
            ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(base / "rgs_model_vs_local_bkg.png", dpi=140)
    print(f"\nWrote {base / 'rgs_model_vs_local_bkg.png'}")


if __name__ == "__main__":
    main()
