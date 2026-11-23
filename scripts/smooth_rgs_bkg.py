#!/usr/bin/env python
"""Noise-free RGS background: smoothed local background, with tests of the smoothing assumptions.

Why: the local RGS background (rgsproc BGSPEC) is noisy (only ~600-3000 counts per spectrum and scaled
by ~1.3 to the source region), and SPEX treats a subtracted background as exact. The rgsproc model
background was tested and over-predicts by 10-20% above 20 A (docs/phase_a_results.md), so we use the
local background but remove its noise.

Method (per RGS, per order):
  1. SHAPE from the Full-observation background (most counts): background density per unit BACKSCAL,
     smoothed with a Gaussian of sigma SIGMA_A by normalised convolution SEPARATELY within each CCD
     segment (segments split at runs >= GAP_CH dead channels), so chip edges/gaps are not smeared and
     single dead columns are handled by the BACKSCAL weighting.
  2. Each interval: expected counts = shape density x that interval's per-channel BACKSCAL, scaled so
     the total equals that interval's raw background counts (one normalisation per RGS/order).
Tests (Poisson simulations from the smooth model, re-smoothed each time):
  A. Narrow features: scan the raw Full background with windows of 0.05/0.1/0.2 A; max |significance|
     of raw vs smooth compared with N_SIM simulations -> global p-value. Small p = real narrow structure
     that smoothing would erase (then it must NOT be smoothed away).
  B. Constant shape: Cash statistic of each interval's raw background vs its scaled smooth model,
     compared with simulations -> p-value. Plus per-segment normalisation ratios.
Spikes: hot pixels not flagged by rgsproc show up as narrow excesses in the background (found by test A
on the first pass). They are detected iteratively (channel or 5-channel window with Poisson p < SPIKE_P
above the smooth model), excluded from the smoothing, and written to bkg_spikes.json; a3_rgs_mask.py
turns them into masked channels (bit 2 + flagged neighbours), because a hot pixel can also put counts in
the SOURCE region, where no background subtraction removes it. Test A is then run with spikes masked.
Outputs (next to the inputs; nothing overwritten):
  <dir>/rgs{inst}_bkgsm_o{order}_{name}.fits  (RATE column, POISSERR=F, STAT_ERR = smoothing error)
  products/<obsid>/rgs/bkg_smooth_report.json, bkg_smooth_check.png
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
from scipy.ndimage import convolve1d
from scipy.stats import poisson

REPO = Path(__file__).resolve().parents[1]
HC = 12.398419843
SIGMA_A = 0.3        # smoothing sigma in Angstrom (RGS FWHM ~0.07 A; this is ~10x)
GAP_CH = 5           # a run of >= this many dead channels splits CCD segments
WINDOWS_A = (0.05, 0.1, 0.2)
N_SIM = 500
SPIKE_P = 1e-4      # per-channel/window Poisson threshold for hot-pixel spikes
SPIKE_PAD_A = 0.02  # spike channels are padded by this much on each side
INTERVALS = {"Full": "time_intervals/Full", "Persistent": "time_intervals/Persistent",
             "Shallow": "time_intervals/Shallow", "Dipping": "time_intervals/Dipping",
             "Eclipse": "time_intervals/Eclipse", "LowFlux": "flux_resolved/LowFlux",
             "HighFlux": "flux_resolved/HighFlux"}
rng = np.random.default_rng(20261123)


def read(rgs, name, inst, order):
    d = rgs / INTERVALS[name]
    b = fits.open(d / f"rgs{inst}_bkg_o{order}_{name}.fits")
    s = fits.open(d / f"rgs{inst}_src_o{order}_{name}.fits")["SPECTRUM"]
    eb = fits.open(d / f"rgs{inst}_o{order}_{name}.rmf")["EBOUNDS"].data
    lam = HC / (0.5 * (eb["E_MIN"] + eb["E_MAX"]))
    bs = np.asarray(b["SPECTRUM"].data["BACKSCAL"], float)
    good = (bs > 0) & (np.asarray(s.data["QUALITY"]) == 0)
    return d, b, np.asarray(b["SPECTRUM"].data["COUNTS"], float), bs, good, lam


def segments(good, lam):
    """Index arrays (in wavelength order) of contiguous CCD segments."""
    o = np.argsort(lam)
    g = good[o]
    segs, cur, bad_run = [], [], 0
    for k, idx in enumerate(o):
        if g[k]:
            if bad_run >= GAP_CH and cur:
                segs.append(np.array(cur))
                cur = []
            cur.append(idx)
            bad_run = 0
        else:
            bad_run += 1
    if cur:
        segs.append(np.array(cur))
    return segs


def smooth_density(counts, bs, good, lam, segs):
    """Normalised convolution: smooth(counts)/smooth(backscal) within each segment."""
    dens = np.zeros_like(counts)
    dl = np.median(np.abs(np.diff(np.sort(lam))))
    half = int(4 * SIGMA_A / dl)
    x = np.arange(-half, half + 1)
    ker = np.exp(-0.5 * (x * dl / SIGMA_A) ** 2)
    for seg in segs:
        # zero-padded, length-preserving; dividing by the smoothed weights corrects the segment edges
        c = convolve1d(counts[seg].astype(float), ker, mode="constant", cval=0.0)
        w = convolve1d(bs[seg].astype(float), ker, mode="constant", cval=0.0)
        dens[seg] = np.where(w > 0, c / w, 0)
    return dens


def find_spikes(counts, bs, good, lam):
    """Iteratively flag hot-pixel spikes; returns boolean array (channel order) of spike channels."""
    spikes = np.zeros(len(counts), bool)
    o = np.argsort(lam)
    dl = np.median(np.abs(np.diff(lam[o])))
    pad = max(1, int(round(SPIKE_PAD_A / dl)))
    for _ in range(10):
        g = good & ~spikes
        segs = segments(g, lam)
        d = smooth_density(np.where(g, counts, 0), np.where(g, bs, 0), g, lam, segs)
        m = d * bs * (counts[g].sum() / max((d * bs)[g].sum(), 1e-12))
        new = np.zeros_like(spikes)
        # single channels
        p1 = poisson.sf(counts - 1, np.maximum(m, 1e-9))
        new |= g & (counts > 0) & (p1 < SPIKE_P)
        # windows of fixed WAVELENGTH width (order-2 channels are narrower than order-1 ones)
        for wa in (0.05, 0.1):
            n = max(3, int(round(wa / dl)) | 1)
            rw = np.convolve(np.where(g, counts, 0)[o], np.ones(n), "same")
            mw = np.convolve(np.where(g, m, 0)[o], np.ones(n), "same")
            pw = poisson.sf(rw - 1, np.maximum(mw, 1e-9))
            hit = np.zeros(len(o), bool)
            for k in np.where((pw < SPIKE_P) & (rw > 0))[0]:
                hit[max(0, k - n // 2):k + n // 2 + 1] = True
            win = np.zeros_like(spikes)
            win[o] = hit
            # within a significant window, flag the channels that carry the excess
            new |= win & g & (counts > m + 2 * np.sqrt(np.maximum(m, 1)))
        new &= ~spikes
        if not new.any():
            break
        spikes |= new
    # pad
    sp_o = spikes[o].copy()
    for k in np.where(spikes[o])[0]:
        sp_o[max(0, k - pad):k + pad + 1] = True
    out = np.zeros_like(spikes)
    out[o] = sp_o & good[o]
    return out


def scan_max(raw, model, lam, good, width):
    """Max |z| of (raw - model) over sliding windows of given width (in A), Poisson-ish z."""
    o = np.argsort(lam)
    r, m, g = raw[o], model[o], good[o]
    r, m = np.where(g, r, 0), np.where(g, m, 0)
    dl = np.median(np.abs(np.diff(lam[o])))
    n = max(1, int(round(width / dl)))
    k = np.ones(n)
    R = np.convolve(r, k, "valid")
    M = np.convolve(m, k, "valid")
    ok = M > 0.5
    z = (R[ok] - M[ok]) / np.sqrt(M[ok])
    return float(np.max(np.abs(z))) if ok.any() else 0.0


def cash(raw, model, good):
    m = np.where(good & (model > 0), model, 1e-12)
    r = np.where(good, raw, 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(r > 0, r * np.log(r / m), 0)
    return float(2 * np.sum(np.where(good, m - r + t, 0)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--obsid", default="0865600201")
    ap.add_argument("--orders", default="1,2")
    args = ap.parse_args()
    rgs = REPO / "products" / args.obsid / "rgs"
    report = {"sigma_A": SIGMA_A, "gap_ch": GAP_CH, "n_sim": N_SIM, "spike_p": SPIKE_P, "spectra": {}}
    spike_list = {}
    fig, axes = plt.subplots(2, 2, figsize=(14, 8))

    for order in map(int, args.orders.split(",")):
        for inst in (1, 2):
            tag = f"rgs{inst}_o{order}"
            _, _, cF, bsF, gF0, lamF = read(rgs, "Full", inst, order)
            spk = find_spikes(cF, bsF, gF0, lamF)
            gF = gF0 & ~spk
            spike_list.setdefault(tag, [])
            o_ = np.argsort(lamF)
            run = []
            for k in o_:
                if spk[k]:
                    run.append(float(lamF[k]))
                elif run:
                    spike_list[tag].append([round(min(run), 3), round(max(run), 3)])
                    run = []
            segs = segments(gF, lamF)
            densF = smooth_density(cF, bsF, gF, lamF, segs)
            modF = densF * bsF * (cF[gF].sum() / (densF * bsF)[gF].sum())
            rep = {"n_segments": len(segs), "spikes_A": spike_list[tag],
                   "segments_A": [[round(float(lamF[s].min()), 2), round(float(lamF[s].max()), 2)] for s in segs],
                   "full_bkg_counts": float(cF[gF].sum()), "narrow_scan": {}, "intervals": {}}

            # Test A: narrow features in the Full background
            obs = {w: scan_max(cF, modF, lamF, gF, w) for w in WINDOWS_A}
            sims = {w: [] for w in WINDOWS_A}
            for _ in range(N_SIM):
                fake = rng.poisson(np.where(gF, modF, 0)).astype(float)
                d = smooth_density(fake, bsF, gF, lamF, segs)
                mf = d * bsF * (fake[gF].sum() / max((d * bsF)[gF].sum(), 1e-9))
                for w in WINDOWS_A:
                    sims[w].append(scan_max(fake, mf, lamF, gF, w))
            for w in WINDOWS_A:
                p = float((np.array(sims[w]) >= obs[w]).mean())
                rep["narrow_scan"][f"{w}A"] = {"max_abs_z": obs[w], "sim_median": float(np.median(sims[w])), "p_global": p}

            # Each interval: scaled shape + test B
            for name in INTERVALS:
                try:
                    d, bhdu, c, bs, g, lam = read(rgs, name, inst, order)
                except FileNotFoundError:
                    continue
                g = g & ~spk
                shape = densF * bs
                norm = c[g].sum() / max(shape[g].sum(), 1e-12)
                model = shape * norm
                C = cash(c, model, g)
                simC = [cash(rng.poisson(np.where(g, model, 0)).astype(float), model, g) for _ in range(N_SIM)]
                pC = float((np.array(simC) >= C).mean())
                seg_ratio = []
                for sg in segments(g, lam):
                    e = model[sg].sum()
                    if e > 5:
                        seg_ratio.append([round(float(lam[sg].min()), 1), round(float(lam[sg].max()), 1),
                                          round(float(c[sg].sum() / e), 2), round(float(1 / np.sqrt(e)), 2)])
                # smoothing error per channel: relative error of the shape ~ 1/sqrt(effective Full counts in kernel)
                dl = np.median(np.abs(np.diff(np.sort(lamF))))
                n_eff = np.maximum(densF * bsF * np.sqrt(2 * np.pi) * SIGMA_A / dl, 1)
                rel = np.sqrt(1 / n_eff + 1 / max(c[g].sum(), 1))
                exp = bhdu["SPECTRUM"].header["EXPOSURE"]
                rate = np.where(g, model, 0) / exp
                out = d / f"rgs{inst}_bkgsm_o{order}_{name}.fits"
                cols = [fits.Column("CHANNEL", "J", array=np.asarray(bhdu["SPECTRUM"].data["CHANNEL"])),
                        fits.Column("RATE", "E", unit="count/s", array=rate),
                        fits.Column("STAT_ERR", "E", unit="count/s", array=rate * rel),
                        fits.Column("QUALITY", "I", array=np.asarray(bhdu["SPECTRUM"].data["QUALITY"])),
                        fits.Column("AREASCAL", "E", array=np.asarray(bhdu["SPECTRUM"].data["AREASCAL"], float)),
                        fits.Column("BACKSCAL", "E", array=bs)]
                h = fits.BinTableHDU.from_columns(cols, name="SPECTRUM")
                for k in ("TELESCOP", "INSTRUME", "FILTER", "EXPOSURE", "DETCHANS", "CHANTYPE", "RFLORDER",
                          "TSTART", "TSTOP", "MJDREF", "OBS_ID", "OBJECT"):
                    if k in bhdu["SPECTRUM"].header:
                        h.header[k] = bhdu["SPECTRUM"].header[k]
                for k, v in (("HDUCLASS", "OGIP"), ("HDUCLAS1", "SPECTRUM"), ("HDUCLAS2", "BKG"),
                             ("HDUCLAS3", "RATE"), ("POISSERR", False), ("BACKFILE", "none"),
                             ("RESPFILE", "none"), ("ANCRFILE", "none"), ("CORRFILE", "none"),
                             ("CREATOR", "smooth_rgs_bkg.py")):
                    h.header[k] = v
                h.header["COMMENT"] = (f"Smoothed local background: Full-observation shape (sigma {SIGMA_A} A per CCD "
                                       f"segment) scaled to this interval's raw background counts.")
                p = fits.PrimaryHDU()
                p.header["CREATOR"] = "smooth_rgs_bkg.py"
                fits.HDUList([p, h]).writeto(out, overwrite=True)
                rep["intervals"][name] = {"raw_counts": float(c[g].sum()), "cash": C, "cash_sim_median": float(np.median(simC)),
                                          "p_shape": pC, "segment_ratio_obs_over_model": seg_ratio,
                                          "median_rel_err": float(np.median(rel[g])), "file": str(out.relative_to(REPO))}
            report["spectra"][tag] = rep
            print(f"\n{tag}: {len(segs)} CCD segments; Full bkg {rep['full_bkg_counts']:.0f} counts; spikes masked: {spike_list[tag]}")
            for w, v in rep["narrow_scan"].items():
                print(f"  narrow-feature scan {w:>6s}: max|z| {v['max_abs_z']:.2f} (sims median {v['sim_median']:.2f}), global p = {v['p_global']:.3f}")
            for name, v in rep["intervals"].items():
                print(f"  {name:10s} raw {v['raw_counts']:6.0f}  shape test p = {v['p_shape']:.3f}  smoothing rel.err {v['median_rel_err']:.3f}")

            if order == 1:
                ax = axes[0, inst - 1]
                o = np.argsort(lamF)
                k = 20
                sm = lambda x: np.convolve(np.where(gF, x, 0)[o], np.ones(k), "same")  # noqa: E731
                ax.step(lamF[o], sm(cF), where="mid", color="0.5", lw=0.6, label="raw Full bkg (20-ch sum)")
                ax.plot(lamF[o], sm(modF), color="tab:red", lw=1.2, label="smoothed")
                for sg in segs:
                    ax.axvline(lamF[sg].min(), color="tab:blue", lw=0.4, ls=":")
                ax.set_title(f"RGS{inst} o1 Full background")
                ax.set_xlabel("wavelength (A)")
                ax.legend(fontsize=8)
                ax2 = axes[1, inst - 1]
                resid = (sm(cF) - sm(modF)) / np.sqrt(np.maximum(sm(modF), 1))
                ax2.step(lamF[o], resid, where="mid", color="k", lw=0.6)
                ax2.axhline(0, color="tab:red")
                for y in (-3, 3):
                    ax2.axhline(y, color="0.6", ls="--", lw=0.6)
                ax2.set_ylabel("(raw - smooth)/sqrt(smooth), 20-ch sums")
                ax2.set_xlabel("wavelength (A)")
    fig.tight_layout()
    fig.savefig(rgs / "bkg_smooth_check.png", dpi=140)
    with open(rgs / "bkg_spikes.json", "w") as f:
        json.dump({"note": "hot-pixel spikes in the RGS local background (Full obs); mask these channels",
                   "spike_p": SPIKE_P, "pad_A": SPIKE_PAD_A, "spikes_A": spike_list}, f, indent=1)
    with open(rgs / "bkg_smooth_report.json", "w") as f:
        json.dump(report, f, indent=1)
    print(f"\nWrote {rgs / 'bkg_smooth_report.json'} and bkg_smooth_check.png")


if __name__ == "__main__":
    main()
