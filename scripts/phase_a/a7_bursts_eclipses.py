#!/usr/bin/env python
"""Phase A7: search the EPIC-pn light curve for type I X-ray bursts and eclipses.

Works directly from the barycentred clean event file (TIMESYS=TDB) so that bin
size, band and RAWX selection are under our control.

Outputs (products/<obsid>/phase_a/a7/):
  a7_summary.json          eclipse timing, burst candidates, interval overlaps
  a7_lightcurve.png        full light curve + hardness + orbital phase
  a7_eclipse_zoom.png      eclipse ingress/egress per band, source + bkg columns
  a7_burst_scan.png        significance of 1 s / 4 s excursions above local level
  gti_eclipse_totality.txt / gti_burst_exclusion.txt   (MET TDB, start stop)

Ephemeris: Buisson et al. 2021 (MNRAS 503, 5600), NICER.
Geometry:  Knight et al. 2022 (MNRAS 514, 1908).
Bursts:    Buisson et al. 2020 (MNRAS 499, 793): ~3 s rise, decays within ~40 s.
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
from scipy import ndimage, stats

REPO = Path(__file__).resolve().parents[2]

# --- Literature constants -------------------------------------------------------
P_ORB = 76841.3          # s, Buisson+2021
P_ORB_ERR = 1.4
# Mid-eclipse, Buisson+2021: NICER MET (TDB) 195786918.1 +- 0.5 s. NOTE the paper also quotes
# "MJD 58924.052269", but that is UTC: converting the MET with NICER's MJDREF (56658 + 7.7759259e-4,
# TT) gives 58924.0530704, i.e. 69.2 s (= TT-UTC in 2020) later. Using the UTC value produces a
# spurious ~+70 s O-C. We use the MET-derived TT/TDB value.
NICER_MJDREF_TT = 56658 + 7.775925925925930e-4
T0_MJD_TDB = NICER_MJDREF_TT + 195786918.1 / 86400.0   # = 58924.0530704
T0_ERR_S = 0.5
T_ECL = 4098.0           # s, totality duration, Buisson+2021
T_ECL_ERR = 18.0
INCL_DEG = 80.9          # Knight+2022 (Gaussian density profile)
Q_MASS = 0.1402

# --- Selections (match scripts/sas_common.sh) ------------------------------------
SRC_RAWX = (27, 47)
BKG_RAWX = (2, 4)  # the pipeline background columns (A2 decision; scripts/sas_common.sh)
BANDS = {"soft": (500, 2000), "hard": (2000, 10000), "full": (500, 10000)}  # PI = eV

# Interval definitions from scripts/05_extract_time_spectra.sh (MET TDB)
INTERVALS = {
    "Persistent": [(701642768.492053, 701658528.492053)],
    "Dipping": [(701596278.492053, 701625198.492053)],
    "Shallow": [(701592818.492053, 701596278.492053), (701625198.492053, 701628548.492053),
                (701632768.492053, 701642768.492053), (701658528.492053, 701675918.492053)],
}
T_REF_INTERVALS = 701592818.492053  # TSTART of the LC used to define the intervals


def mjd_to_met(mjd, mjdref=50814.0):
    return (mjd - mjdref) * 86400.0


def met_to_mjd(met, mjdref=50814.0):
    return mjdref + met / 86400.0


def load_events(evt_path):
    with fits.open(evt_path) as h:
        d = h["EVENTS"].data
        hdr = h["EVENTS"].header
        gti_ext = [x for x in h if x.name.startswith("STDGTI")][0]
        gti = np.column_stack([gti_ext.data["START"], gti_ext.data["STOP"]])
        assert hdr["TIMESYS"] == "TDB", "expected barycentred events"
        sel = (d["FLAG"] == 0) & (d["PATTERN"] <= 4)
        ev = {k: np.asarray(d[k][sel]) for k in ("TIME", "RAWX", "PI")}
        meta = {k: hdr[k] for k in ("TSTART", "TSTOP", "MJDREF", "TIMESYS", "ONTIME", "LIVETIME")}
    return ev, gti, meta


def gti_exposure(edges, gti):
    """Exposure (s) of each bin [edges[i], edges[i+1]) inside the GTIs."""
    exp = np.zeros(len(edges) - 1)
    for a, b in gti:
        lo = np.clip(edges[:-1], a, b)
        hi = np.clip(edges[1:], a, b)
        exp += np.clip(hi - lo, 0, None)
    return exp


def lightcurve(ev, gti, t0, t1, dt, rawx, pi):
    edges = np.arange(t0, t1 + dt, dt)
    m = (ev["RAWX"] >= rawx[0]) & (ev["RAWX"] <= rawx[1]) & (ev["PI"] >= pi[0]) & (ev["PI"] < pi[1])
    counts, _ = np.histogram(ev["TIME"][m], edges)
    exp = gti_exposure(edges, gti)
    return edges, counts, exp


def rolling_median(x, w):
    return ndimage.median_filter(x, size=w, mode="nearest")


# --- Burst search -----------------------------------------------------------------
def burst_scan(ev, gti, t0, t1, dt, window_s=300.0):
    """Poisson significance of each bin above a running median of its neighbourhood.

    Returns centres, counts, expected, log10 p (one-sided, upper tail).
    """
    edges, c, exp = lightcurve(ev, gti, t0, t1, dt, SRC_RAWX, BANDS["full"])
    good = exp > 0.9 * dt
    rate = np.where(good, c / np.maximum(exp, 1e-9), np.nan)
    # running median ignoring bad bins: interpolate over them first
    idx = np.arange(len(rate))
    r_fill = np.interp(idx, idx[good], rate[good])
    base = rolling_median(r_fill, int(window_s / dt) | 1)
    mu = base * exp
    logp = np.full(len(c), 0.0)
    ok = good & (mu > 0)
    logp[ok] = stats.poisson.logsf(c[ok] - 1, mu[ok]) / np.log(10)
    return 0.5 * (edges[1:] + edges[:-1]), c, mu, logp, good


def group_candidates(t, logp, thresh, gap):
    hits = np.where(logp < thresh)[0]
    groups = []
    for i in hits:
        if groups and t[i] - t[groups[-1][-1]] <= gap:
            groups[-1].append(i)
        else:
            groups.append([i])
    return groups


# --- Eclipse measurement ------------------------------------------------------------
def crossing_time(t, y, level, rising):
    """First time y crosses `level` (linear interpolation) going up (rising) or down."""
    s = y - level
    for i in range(len(s) - 1):
        if np.isnan(s[i]) or np.isnan(s[i + 1]):
            continue
        if (not rising and s[i] > 0 >= s[i + 1]) or (rising and s[i] < 0 <= s[i + 1]):
            return t[i] + (t[i + 1] - t[i]) * s[i] / (s[i] - s[i + 1])
    return np.nan


def measure_eclipse(ev, gti, t_mid_pred, band, dt=20.0, smooth=3):
    """Measure t90/t10 of ingress and egress relative to out-of-eclipse level.

    Out-of-eclipse level: median rate in 800 s windows just outside the
    predicted ingress start / egress end (pre-eclipse dips make this uncertain,
    so the post-egress level is also reported separately).
    """
    half = T_ECL / 2
    t0, t1 = t_mid_pred - half - 3000, t_mid_pred + half + 3000
    edges, c, exp = lightcurve(ev, gti, t0, t1, dt, SRC_RAWX, band)
    good = exp > 0.9 * dt
    rate = np.where(good, c / np.maximum(exp, 1e-9), np.nan)
    tc = 0.5 * (edges[1:] + edges[:-1])
    rs = ndimage.uniform_filter1d(np.nan_to_num(rate, nan=np.nanmedian(rate)), smooth)
    rs[~good] = np.nan

    pre = (tc > t_mid_pred - half - 1100) & (tc < t_mid_pred - half - 300)
    post = (tc > t_mid_pred + half + 400) & (tc < t_mid_pred + half + 1200)
    tot = (tc > t_mid_pred - half + 500) & (tc < t_mid_pred + half - 500)
    lvl_pre, lvl_post = np.nanmedian(rate[pre]), np.nanmedian(rate[post])
    lvl_tot = np.nanmean(rate[tot])
    out_lvl = lvl_post  # pre-eclipse phases are dip-prone; egress side is cleaner
    norm = (rs - lvl_tot) / (out_lvl - lvl_tot)

    ing = tc < t_mid_pred
    egr = tc > t_mid_pred
    res = {
        "band_eV": list(band),
        "rate_pre_eclipse": float(lvl_pre),
        "rate_post_eclipse": float(lvl_post),
        "rate_totality": float(lvl_tot),
        "rate_totality_err": float(np.sqrt(c[tot].sum()) / exp[tot].sum()),
        "totality_fraction_of_post": float(lvl_tot / lvl_post),
        "ingress_t90": crossing_time(tc[ing], norm[ing], 0.9, rising=False),
        "ingress_t10": crossing_time(tc[ing], norm[ing], 0.1, rising=False),
        "egress_t10": crossing_time(tc[egr], norm[egr], 0.1, rising=True),
        "egress_t90": crossing_time(tc[egr], norm[egr], 0.9, rising=True),
    }
    # ingress t90: search backwards from t10 to avoid pre-eclipse dips
    if np.isfinite(res["ingress_t10"]):
        m = (tc < res["ingress_t10"]) & (tc > res["ingress_t10"] - 1500)
        tt, nn = tc[m][::-1], norm[m][::-1]
        res["ingress_t90"] = crossing_time(tt, nn, 0.9, rising=True)
    res["totality_duration"] = res["egress_t10"] - res["ingress_t10"]
    res["mid_totality"] = 0.5 * (res["egress_t10"] + res["ingress_t10"])
    res["ingress_duration"] = res["ingress_t10"] - res["ingress_t90"]
    res["egress_duration"] = res["egress_t90"] - res["egress_t10"]
    return res, (tc, rate, norm)


def overlaps(a, b):
    return max(0.0, min(a[1], b[1]) - max(a[0], b[0]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--obsid", default="0865600201")
    ap.add_argument("--burst-threshold", type=float, default=-7.0,
                    help="log10 Poisson p per bin to flag (default -7: ~0.01 false hits per scan)")
    args = ap.parse_args()

    pn = REPO / "products" / args.obsid / "pn"
    out = REPO / "products" / args.obsid / "phase_a" / "a7"
    out.mkdir(parents=True, exist_ok=True)

    ev, gti, meta = load_events(pn / "pn_clean.evt")
    tstart, tstop = gti[0, 0], gti[-1, 1]
    mjdref = meta["MJDREF"]

    # ---------------- Ephemeris prediction ----------------
    T0 = mjd_to_met(T0_MJD_TDB, mjdref)
    n_lo = int(np.floor((tstart - T0) / P_ORB)) - 1
    n_hi = int(np.ceil((tstop - T0) / P_ORB)) + 1
    preds = []
    for n in range(n_lo, n_hi + 1):
        tm = T0 + n * P_ORB
        if tstart - T_ECL < tm < tstop + T_ECL:
            err = np.hypot(T0_ERR_S, abs(n) * P_ORB_ERR)
            preds.append({"cycle": n, "t_mid_pred": tm, "t_mid_pred_err": err,
                          "ingress_pred": tm - T_ECL / 2, "egress_pred": tm + T_ECL / 2})
    print(f"Predicted eclipses in [{tstart:.1f}, {tstop:.1f}]:")
    for p in preds:
        print(f"  cycle {p['cycle']}: mid {p['t_mid_pred']:.1f} ± {p['t_mid_pred_err']:.1f} "
              f"(rel {p['t_mid_pred'] - T_REF_INTERVALS:.0f} s)")

    # ---------------- Eclipse measurement ----------------
    eclipses = []
    ecl_traces = {}
    for p in preds:
        if not (tstart < p["t_mid_pred"] < tstop):
            continue
        e = {"cycle": p["cycle"], "pred": p, "bands": {}}
        for bname, band in BANDS.items():
            r, tr = measure_eclipse(ev, gti, p["t_mid_pred"], band)
            e["bands"][bname] = r
            ecl_traces[(p["cycle"], bname)] = tr
        full = e["bands"]["full"]
        e["o_minus_c_s"] = full["mid_totality"] - p["t_mid_pred"]
        # Background-column rate during totality vs out of eclipse
        half = T_ECL / 2
        tot_win = (p["t_mid_pred"] - half + 500, p["t_mid_pred"] + half - 500)
        post_win = (p["t_mid_pred"] + half + 400, p["t_mid_pred"] + half + 1200)
        e["rawx_windows"] = {"totality": tot_win, "post_egress": post_win}
        eclipses.append(e)

    # RAWX profile in / out of eclipse (feeds A2 background decision)
    rawx_prof = {}
    if eclipses:
        e = eclipses[0]
        for wname, (a, b) in e["rawx_windows"].items():
            m = (ev["TIME"] >= a) & (ev["TIME"] < b) & (ev["PI"] >= 500) & (ev["PI"] < 10000)
            expo = gti_exposure(np.array([a, b]), gti)[0]
            h, _ = np.histogram(ev["RAWX"][m], bins=np.arange(0.5, 65.5))
            rawx_prof[wname] = {"exposure": expo, "rate_per_col": (h / expo).tolist()}

    # ---------------- Burst search ----------------
    bursts = {}
    scans = {}
    for dt in (1.0, 4.0):
        tc, c, mu, logp, good = burst_scan(ev, gti, tstart, tstop, dt)
        scans[dt] = (tc, c, mu, logp, good)
        groups = group_candidates(tc, logp, args.burst_threshold, gap=60.0)
        cands = []
        for g in groups:
            g = np.array(g)
            k = g[np.argmin(logp[g])]
            cands.append({"t_peak": float(tc[k]), "rel_peak": float(tc[k] - T_REF_INTERVALS),
                          "peak_counts": int(c[k]), "expected": float(mu[k]),
                          "ratio": float(c[k] / mu[k]), "log10p": float(logp[k]), "nbins": int(len(g))})
        n_eff = int(good.sum())
        bursts[f"{dt:g}s"] = {
            "n_bins": n_eff,
            "threshold_log10p": args.burst_threshold,
            "expected_false_hits": float(n_eff * 10 ** args.burst_threshold),
            "min_log10p": float(logp[good].min()),
            "t_min_log10p": float(tc[good][np.argmin(logp[good])]),
            "max_ratio": float(np.nanmax(np.where(good & (mu > 0), c / np.maximum(mu, 1e-9), np.nan))),
            "candidates": cands,
        }
        print(f"Burst scan dt={dt:g}s: {len(cands)} candidates; min log10 p = {logp[good].min():.2f}")

    # Max rate in 1 s / 10 s bins relative to median (sanity)
    edges, c10, e10 = lightcurve(ev, gti, tstart, tstop, 10.0, SRC_RAWX, BANDS["full"])
    g10 = e10 > 9
    r10 = np.where(g10, c10 / np.maximum(e10, 1e-9), np.nan)

    # ---------------- Interval overlaps with eclipse transitions ----------------
    overlap_report = []
    for e in eclipses:
        for bname in ("soft", "full"):
            b = e["bands"][bname]
            span = (b["ingress_t90"] - 0.0, b["egress_t90"])
            if not np.all(np.isfinite(span)):
                continue
            for iname, ivs in INTERVALS.items():
                ov = sum(overlaps(span, iv) for iv in ivs)
                if ov > 0:
                    overlap_report.append({"cycle": e["cycle"], "band": bname, "interval": iname,
                                           "overlap_s": ov, "eclipse_span": span})

    # ---------------- GTI outputs ----------------
    with open(out / "gti_eclipse_totality.txt", "w") as f:
        f.write("# Eclipse totality (between ingress t10 and egress t10, 0.5-10 keV), MET TDB\n")
        f.write("# Shrunk by 100 s each side as a margin against residual transition flux.\n")
        for e in eclipses:
            b = e["bands"]["full"]
            f.write(f"{b['ingress_t10'] + 100:.3f} {b['egress_t10'] - 100:.3f}\n")
    with open(out / "gti_burst_exclusion.txt", "w") as f:
        f.write("# Burst exclusion windows (peak -20 s, +200 s), MET TDB. Empty = no bursts.\n")
        for cand in bursts["1s"]["candidates"]:
            if cand["ratio"] > 2:
                f.write(f"{cand['t_peak'] - 20:.3f} {cand['t_peak'] + 200:.3f}\n")

    # ---------------- Summary JSON ----------------
    def clean(o):
        if isinstance(o, dict):
            return {str(k): clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, (np.floating, float)):
            return None if not np.isfinite(o) else float(o)
        if isinstance(o, np.integer):
            return int(o)
        return o

    summary = {
        "obsid": args.obsid,
        "event_file": str((pn / "pn_clean.evt").relative_to(REPO)),
        "selection": {"src_rawx": SRC_RAWX, "bkg_rawx": BKG_RAWX, "pattern": "<=4", "flag": 0},
        "gti_span": [tstart, tstop], "gti_mjd_tdb": [met_to_mjd(tstart, mjdref), met_to_mjd(tstop, mjdref)],
        "t_ref_intervals": T_REF_INTERVALS,
        "ephemeris": {"P": P_ORB, "P_err": P_ORB_ERR, "T0_mjd_tdb": T0_MJD_TDB, "T0_met": T0,
                      "t_ecl": T_ECL, "t_ecl_err": T_ECL_ERR, "ref": "Buisson+2021",
                      "incl_deg": INCL_DEG, "q": Q_MASS, "geom_ref": "Knight+2022"},
        "predicted_eclipses": preds,
        "eclipses": eclipses,
        "rawx_profile": rawx_prof,
        "bursts": bursts,
        "max_rate_10s": float(np.nanmax(r10)), "median_rate_10s": float(np.nanmedian(r10)),
        "interval_overlap_with_eclipse_transitions": overlap_report,
    }
    with open(out / "a7_summary.json", "w") as f:
        json.dump(clean(summary), f, indent=2)

    # ---------------- Plots ----------------
    phase = lambda t: ((t - T0) / P_ORB + 0.5) % 1 - 0.5  # noqa: E731

    fig, axes = plt.subplots(3, 1, figsize=(15, 10), sharex=True,
                             gridspec_kw={"height_ratios": [3, 1.3, 1.3]})
    dtp = 50.0
    lcs = {}
    for bname, band in BANDS.items():
        ed, cc, ee = lightcurve(ev, gti, tstart, tstop, dtp, SRC_RAWX, band)
        gg = ee > 0.5 * dtp
        lcs[bname] = (0.5 * (ed[1:] + ed[:-1]), np.where(gg, cc / np.maximum(ee, 1e-9), np.nan),
                      np.where(gg, np.sqrt(cc) / np.maximum(ee, 1e-9), np.nan))
    edb, cb, eb = lightcurve(ev, gti, tstart, tstop, dtp, BKG_RAWX, BANDS["full"])
    rb = np.where(eb > 0.5 * dtp, cb / np.maximum(eb, 1e-9), np.nan)
    x = lambda t: (t - T_REF_INTERVALS) / 1e3  # noqa: E731
    tc, rf, ef = lcs["full"]
    ax = axes[0]
    colors = {"Persistent": "tab:green", "Dipping": "tab:red", "Shallow": "tab:orange"}
    for iname, ivs in INTERVALS.items():
        for k, (a, b) in enumerate(ivs):
            ax.axvspan(x(a), x(b), color=colors[iname], alpha=0.12, lw=0, label=iname if k == 0 else None)
    for p in preds:
        ax.axvspan(x(p["ingress_pred"]), x(p["egress_pred"]), color="0.5", alpha=0.25, lw=0,
                   label="Predicted eclipse (Buisson+21)")
    ax.step(x(tc), rf, where="mid", color="k", lw=0.6, label="pn src RAWX 27-47, 0.5-10 keV")
    ax.step(x(tc), rb * (SRC_RAWX[1] - SRC_RAWX[0] + 1) / (BKG_RAWX[1] - BKG_RAWX[0] + 1),
            where="mid", color="tab:blue", lw=0.6, label=f"bkg RAWX {BKG_RAWX[0]}-{BKG_RAWX[1]} (scaled to src width)")
    for cand in bursts["1s"]["candidates"]:
        ax.axvline(x(cand["t_peak"]), color="m", ls="--", lw=1)
    ax.set_ylabel(f"rate (c/s, {dtp:g} s bins)")
    ax.set_yscale("log")
    ax.legend(ncol=3, fontsize=8, loc="lower left")
    sec = ax.secondary_xaxis("top", functions=(lambda r: phase(r * 1e3 + T_REF_INTERVALS),
                                               lambda ph: ph))
    sec.set_xlabel("orbital phase (Buisson+21 ephemeris; non-monotonic axis, use ticks only)")
    sec.remove()
    ph_ticks = np.arange(-0.5, 0.75, 0.1)
    for ph in ph_ticks:
        for n in range(n_lo, n_hi + 1):
            t = T0 + (n + ph) * P_ORB
            if tstart < t < tstop:
                ax.text(x(t), ax.get_ylim()[1], f"{ph % 1:.1f}", ha="center", va="bottom", fontsize=7)
    ax.set_title("Swift J1858.6-0814  XMM 0865600201  pn  (orbital phase marked along top)", pad=14)

    ts, rs_, _ = lcs["soft"]
    th, rh, _ = lcs["hard"]
    axes[1].step(x(ts), rh / rs_, where="mid", color="k", lw=0.6)
    axes[1].set_ylabel("HR (2-10)/(0.5-2)")
    axes[1].set_ylim(0, np.nanpercentile(rh / rs_, 99.5) * 1.2)
    sc_tc, sc_c, sc_mu, sc_lp, sc_g = scans[1.0]
    axes[2].plot(x(sc_tc[sc_g]), -sc_lp[sc_g], ",", color="k")
    sc4 = scans[4.0]
    axes[2].plot(x(sc4[0][sc4[4]]), -sc4[3][sc4[4]], ",", color="tab:blue")
    axes[2].axhline(-args.burst_threshold, color="m", ls="--", lw=1)
    axes[2].set_ylabel("-log10 p\n(1 s black, 4 s blue)")
    axes[2].set_xlabel(f"time since {T_REF_INTERVALS:.2f} MET (ks)  [same origin as interval definitions]")
    fig.tight_layout()
    fig.savefig(out / "a7_lightcurve.png", dpi=150)
    plt.close(fig)

    for e in eclipses:
        fig, axs = plt.subplots(1, 2, figsize=(14, 5))
        for bname, col in zip(("soft", "hard", "full"), ("tab:red", "tab:blue", "k")):
            tc_, rate_, norm_ = ecl_traces[(e["cycle"], bname)]
            tm = e["pred"]["t_mid_pred"]
            axs[0].step(tc_ - tm, norm_, where="mid", color=col, lw=0.8, label=bname)
            b = e["bands"][bname]
            for key in ("ingress_t90", "ingress_t10", "egress_t10", "egress_t90"):
                if b[key] is not None and np.isfinite(b[key]):
                    axs[0].axvline(b[key] - tm, color=col, ls=":", lw=0.8)
        for s in (-1, 1):
            axs[0].axvline(s * T_ECL / 2, color="0.5", lw=2, alpha=0.5)
        axs[0].axhline(0.1, color="0.7", lw=0.5)
        axs[0].axhline(0.9, color="0.7", lw=0.5)
        fb = e["bands"]["full"]
        if all(fb.get(k) is not None for k in ("ingress_t10", "egress_t10")):
            tm = e["pred"]["t_mid_pred"]
            i10, e10 = fb["ingress_t10"] - tm, fb["egress_t10"] - tm
            axs[0].annotate("", xy=(i10, 0.5), xytext=(e10, 0.5),
                            arrowprops=dict(arrowstyle="<->", color="0.3", lw=1))
            axs[0].text(0.5 * (i10 + e10), 0.56, f"totality {e10 - i10:.0f} s", ha="center", fontsize=9, color="0.2")
            axs[0].text(i10 - 200, 1.48, "ingress", ha="right", fontsize=9, color="0.2")
            axs[0].text(e10 + 200, 1.48, "egress", ha="left", fontsize=9, color="0.2")
        if rawx_prof:
            for wname, col in (("post_egress", "k"), ("totality", "tab:red")):
                a, b = e["rawx_windows"][wname]
                axs[0].axvspan(a - e["pred"]["t_mid_pred"], b - e["pred"]["t_mid_pred"], ymin=0.0, ymax=0.04,
                               color=col, alpha=0.6, lw=0)
        axs[0].text(0.5, 0.055, "bars at bottom: windows used for the column profile (right)", transform=axs[0].transAxes,
                    fontsize=7.5, color="0.4", va="bottom", ha="center")
        axs[0].set_xlabel("time from predicted mid-eclipse (s)")
        axs[0].set_ylabel("rate / out-of-eclipse rate (20 s bins, 3-bin smooth)")
        axs[0].set_ylim(-0.3, 1.6)
        axs[0].legend(loc="upper center", bbox_to_anchor=(0.5, 0.9), fontsize=8,
                      title="dotted: 90% / 10% crossings\ngrey bars: predicted contacts", title_fontsize=7.5)
        axs[0].set_title(f"Eclipse (orbit {e['cycle']} after the ephemeris epoch): observed - predicted "
                         f"mid-eclipse = {e['o_minus_c_s']:.0f} s (prediction ±{e['pred']['t_mid_pred_err']:.0f} s)",
                         fontsize=10)
        if rawx_prof:
            cols = np.arange(1, 65)
            for wname, col in (("post_egress", "k"), ("totality", "tab:red")):
                axs[1].step(cols, rawx_prof[wname]["rate_per_col"], where="mid", color=col,
                             label={"post_egress": "after eclipse (800 s, +2449 to +3249 s)",
                                    "totality": "during totality (source hidden)"}[wname])
            axs[1].axvspan(*SRC_RAWX, color="tab:green", alpha=0.1, label=f"src (RAWX {SRC_RAWX[0]}-{SRC_RAWX[1]})")
            axs[1].axvspan(*BKG_RAWX, color="tab:blue", alpha=0.15, label=f"bkg (RAWX {BKG_RAWX[0]}-{BKG_RAWX[1]})")
            axs[1].set_yscale("log")
            axs[1].set_xlabel("RAWX")
            axs[1].set_ylabel("rate per column (c/s, 0.5-10 keV)")
            axs[1].legend()
            axs[1].set_title("Counts across the CCD columns: source visible vs hidden", fontsize=10)
        fig.tight_layout()
        fig.savefig(out / f"a7_eclipse_zoom_cycle{e['cycle']}.png", dpi=150)
        plt.close(fig)

    print(json.dumps(clean({"eclipses": [{"cycle": e["cycle"], "O-C": e["o_minus_c_s"],
                                          **{b: {k: v for k, v in e["bands"][b].items()} for b in e["bands"]}}
                                         for e in eclipses],
                            "overlaps": overlap_report,
                            "bursts": {k: {kk: vv for kk, vv in v.items()} for k, v in bursts.items()},
                            "max_rate_10s": float(np.nanmax(r10)), "median_rate_10s": float(np.nanmedian(r10))}),
                     indent=1))
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
