#!/usr/bin/env python
"""Single source of truth for all time selections (pn AND RGS).

Writes one GTI FITS file per interval into products/<obsid>/gti/, in two time systems:
  <name>_tdb.fits  barycentred MET (TDB)   -> pn  (pn_clean.evt is barycentred)
  <name>_tt.fits   spacecraft MET (TT)     -> RGS (rgsproc event lists are NOT barycentred)
TT-TDB here is 72.6-80.7 s and drifts ~8 s over the observation; the mapping is interpolated
from the paired event lists pn_clean.evt (TDB) / no_barycorr_pn_clean.fits (TT).

Intervals (all intersected with the pn STDGTI):
  Full        whole pn GTI
  Persistent  as defined in notebook 05
  Dipping     as defined in notebook 05
  Shallow     notebook 05 pieces, minus the eclipse ingress/egress (soft-band t90 from
              phase_a/a7, +-TRIM_MARGIN_S)
  Eclipse     totality (phase_a/a7/gti_eclipse_totality.txt): background cross-check
  Dipping_LowFlux / Dipping_HighFlux
              Dipping split on BIN_S bins of the RAW (not background-subtracted) pn source
              rate, threshold = FLUX_FRAC x mean Persistent rate on the same light curve.
              Only bins fully inside the GTI are used.  (Replaces the 1 s, background-subtracted
              epiclccorr split, which put every second containing a background event in LowFlux.)

No SAS needed.  Run with the henv python:  python scripts/make_interval_gtis.py
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time

REPO = Path(__file__).resolve().parents[1]

INTERVALS = {  # TDB MET, from notebook 05 / scripts 05 (pre-2026-11-23)
    "Persistent": [(701642768.492053, 701658528.492053)],
    "Dipping": [(701596278.492053, 701625198.492053)],
    "Shallow": [(701592818.492053, 701596278.492053), (701625198.492053, 701628548.492053),
                (701632768.492053, 701642768.492053), (701658528.492053, 701675918.492053)],
}
SRC_RAWX = (27, 47)
BIN_S = 50.0
FLUX_FRAC = 0.5
TRIM_MARGIN_S = 50.0


def intersect(a, b):
    out = []
    for s1, e1 in a:
        for s2, e2 in b:
            s, e = max(s1, s2), min(e1, e2)
            if e > s:
                out.append((s, e))
    return sorted(out)


def subtract(a, cut):
    """a minus the single window cut=(s,e)."""
    out = []
    for s, e in a:
        if e <= cut[0] or s >= cut[1]:
            out.append((s, e))
            continue
        if s < cut[0]:
            out.append((s, cut[0]))
        if e > cut[1]:
            out.append((cut[1], e))
    return out


def merge(iv, gap=1e-6):
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1] + gap:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def write_gti(path, iv, timesys, timeref, mjdref, comment):
    cols = [fits.Column("START", "D", unit="s", array=np.array([s for s, _ in iv])),
            fits.Column("STOP", "D", unit="s", array=np.array([e for _, e in iv]))]
    h = fits.BinTableHDU.from_columns(cols, name="STDGTI")
    for k, v in (("CREATOR", "make_interval_gtis.py"), ("DATE", Time.now().isot[:19]), ("HDUCLASS", "OGIP"),("HDUCLAS1", "GTI"), ("HDUCLAS2", "STANDARD"),
                 ("TIMESYS", timesys), ("TIMEREF", timeref), ("MJDREF", mjdref), ("TIMEUNIT", "s"),
                 ("TSTART", iv[0][0] if iv else 0.0), ("TSTOP", iv[-1][1] if iv else 0.0),
                 ("ONTIME", float(sum(e - s for s, e in iv)))):
        h.header[k] = v
    h.header["COMMENT"] = comment
    h.header["COMMENT"] = "Written by scripts/make_interval_gtis.py"
    p = fits.PrimaryHDU()
    p.header["CREATOR"] = "make_interval_gtis.py"
    p.header["DATE"] = Time.now().isot[:19]
    fits.HDUList([p, h]).writeto(path, overwrite=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--obsid", default="0865600201")
    args = ap.parse_args()
    pn = REPO / "products" / args.obsid / "pn"
    out = REPO / "products" / args.obsid / "gti"
    out.mkdir(parents=True, exist_ok=True)
    a7 = REPO / "products" / args.obsid / "phase_a" / "a7"

    with fits.open(pn / "pn_clean.evt") as h:
        d = h["EVENTS"].data
        mjdref = h["EVENTS"].header["MJDREF"]
        gti = merge([tuple(r) for r in np.column_stack([h["STDGTI04"].data["START"], h["STDGTI04"].data["STOP"]])])
        t_tdb = np.asarray(d["TIME"])
        sel = (d["FLAG"] == 0) & (d["PATTERN"] <= 4) & (d["PI"] >= 500) & (d["PI"] < 10000) & \
              (d["RAWX"] >= SRC_RAWX[0]) & (d["RAWX"] <= SRC_RAWX[1])
        t_src = t_tdb[sel]
    with fits.open(pn / "no_barycorr_pn_clean.fits") as h:
        t_tt = np.asarray(h["EVENTS"].data["TIME"])
    assert len(t_tt) == len(t_tdb), "paired event lists differ in length"
    step = max(1, len(t_tdb) // 20000)
    knots_tdb, knots_tt = t_tdb[::step], t_tt[::step]
    off = knots_tt - knots_tdb

    def to_tt(t):
        return t + np.interp(t, knots_tdb, off)  # linear extrapolation not needed: interp clamps

    ivs = {"Full": gti}
    for k, v in INTERVALS.items():
        ivs[k] = intersect(v, gti)

    # Eclipse and Shallow trim
    a7s = json.load(open(a7 / "a7_summary.json"))
    ecl = a7s["eclipses"][0]["bands"]
    soft = ecl["soft"]
    trans_lo = min(soft["ingress_t90"], ecl["full"]["ingress_t90"]) - TRIM_MARGIN_S
    trans_hi = max(soft["egress_t90"], ecl["full"]["egress_t90"]) + TRIM_MARGIN_S
    ivs["Shallow"] = subtract(ivs["Shallow"], (trans_lo, trans_hi))
    tot = [tuple(map(float, ln.split())) for ln in open(a7 / "gti_eclipse_totality.txt") if not ln.startswith("#")]
    ivs["Eclipse"] = intersect(tot, gti)

    # Flux split
    edges = np.arange(gti[0][0], gti[-1][1] + BIN_S, BIN_S)
    counts, _ = np.histogram(t_src, edges)
    expo = np.zeros(len(edges) - 1)
    for s, e in gti:
        expo += np.clip(np.minimum(edges[1:], e) - np.maximum(edges[:-1], s), 0, None)
    full = expo >= BIN_S - 1e-6
    rate = np.where(full, counts / np.maximum(expo, 1e-9), np.nan)
    mid = 0.5 * (edges[1:] + edges[:-1])

    def in_iv(t, iv):
        m = np.zeros(len(t), bool)
        for s, e in iv:
            m |= (t >= s) & (t < e)
        return m

    pers_bins = full & in_iv(edges[:-1], ivs["Persistent"]) & in_iv(edges[1:] - 1e-6, ivs["Persistent"])
    pers_mean = float(np.nansum(counts[pers_bins]) / np.nansum(expo[pers_bins]))
    thr = FLUX_FRAC * pers_mean
    dip_bins = full & in_iv(edges[:-1], ivs["Dipping"]) & in_iv(edges[1:] - 1e-6, ivs["Dipping"])
    low = [(edges[i], edges[i + 1]) for i in np.where(dip_bins & (rate < thr))[0]]
    high = [(edges[i], edges[i + 1]) for i in np.where(dip_bins & (rate >= thr))[0]]
    ivs["Dipping_LowFlux"] = merge(low)
    ivs["Dipping_HighFlux"] = merge(high)

    summary = {"bin_s": BIN_S, "flux_frac": FLUX_FRAC, "persistent_mean_raw_rate": pers_mean,
               "threshold_raw_rate": thr, "shallow_trim_window_tdb": [trans_lo, trans_hi],
               "tt_minus_tdb_range_s": [float(off.min()), float(off.max())], "intervals": {}}
    for name, iv in ivs.items():
        iv = merge(iv)
        write_gti(out / f"{name}_tdb.fits", iv, "TDB", "SOLARSYSTEM", mjdref,
                  f"{name}: barycentred MET, for pn_clean.evt")
        iv_tt = [(float(to_tt(np.array(s))), float(to_tt(np.array(e)))) for s, e in iv]
        write_gti(out / f"{name}_tt.fits", iv_tt, "TT", "LOCAL", mjdref,
                  f"{name}: spacecraft MET (TT), for RGS (non-barycentred) event lists")
        ont = sum(e - s for s, e in iv)
        summary["intervals"][name] = {"n_gti": len(iv), "ontime_s": ont}
        print(f"{name:17s} {len(iv):4d} GTIs  {ont:9.1f} s")
    ont = summary["intervals"]
    print(f"Low+High-Dipping = {ont['Dipping_LowFlux']['ontime_s'] + ont['Dipping_HighFlux']['ontime_s'] - ont['Dipping']['ontime_s']:.1f} s "
          f"(dropped partial bins); threshold {thr:.3f} c/s raw (Persistent mean {pers_mean:.3f})")
    with open(out / "intervals_summary.json", "w") as f:
        json.dump(summary, f, indent=1)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
