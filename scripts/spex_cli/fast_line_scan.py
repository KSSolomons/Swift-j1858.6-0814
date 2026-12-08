#!/usr/bin/env python
"""Fast (numpy) re-implementation of the RGS line scan, for the Phase C4 look-elsewhere simulations.

SPEX is used once, to export the frozen joint baseline model per channel; everything else happens here:
  * counts per channel from the SPEX .spo files (source + background rate x exposure; whole numbers),
  * the baseline model per channel from a SPEX `plot adum` dump without obin (converted to counts with a per-channel
    factor fixed by the background column, which the dump and the .spo both contain),
  * the obin bins of the real fit from the binned baseline dump (bin edges in A),
  * line templates by folding a Gaussian, multiplied by the absorber transmission T(E) (SPEX model dumped with and
    without the hot absorbers on a 0.05 eV grid, fast/trans/), through the SPEX .res response (exposure and
    instrument normalisations applied),
  * C-stat with the background treated as known (as SPEX does), minimised over one line normalisation that may be
    negative, by safeguarded Newton iterations, vectorised over all trial lines.

Validation (run first, always): reproduce SPEX's baseline C and the SPEX scan Delta C (rgs_line_scan.py CSVs).
Then `simulate` draws Poisson spectra from the baseline (no lines), scans each and stores, per simulation, the max
Delta C per sign and width plus the 2nd/3rd highest and the count above thresholds (plan §4 C4).
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy import sparse
from scipy.special import ndtr

REPO = Path(__file__).resolve().parents[2]
HC = 12.398419843
C_KMS = 299792.458
INST = [("rgs1", "Persistent"), ("rgs2", "Persistent"), ("rgs1", "Shallow"), ("rgs2", "Shallow")]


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


def read_res(path):
    """SPEX .res -> sparse (n_groups x n_chan) response, group energy bounds (keV)."""
    f = fits.open(path)
    g = f["SPEX_RESP_GROUP"].data
    r = np.asarray(f["SPEX_RESP_RESP"].data["Response"], dtype=np.float64)
    nchan = int(f["SPEX_RESP_ICOMP"].data["NCHAN"][0])
    nc = g["NC"].astype(np.int64)
    rows = np.repeat(np.arange(len(g)), nc)
    starts = np.repeat(g["IC1"].astype(np.int64) - 1, nc)
    offs = np.arange(nc.sum()) - np.repeat(np.cumsum(nc) - nc, nc)
    cols = starts + offs
    R = sparse.csr_matrix((r[: nc.sum()], (rows, cols)), shape=(len(g), nchan))
    return R, g["EG1"].astype(float), g["EG2"].astype(float)


class Setup:
    """Binned data, baseline model and response for the joint Persistent+Shallow RGS fit."""

    def __init__(self, obsid="0865600201", joint="joint_Persistent_Shallow", inst=None):
        """inst: [(rgs, interval), ...] in SPEX instrument order (default: the 2020 Persistent+Shallow set)."""
        inst = INST if inst is None else inst
        spex = REPO / "products" / obsid / "rgs" / "spex"
        jdir = spex / joint
        chan = read_adum(jdir / "fast" / "chan.qdp")
        binned = read_adum(jdir / "baseline" / "rgs_data.qdp")
        stdout = (jdir / "baseline" / "stdout.txt").read_text()
        insn = {int(i): float(v) for i, v in re.findall(r"Instrument\s+(\d+) region\s+1 has norm\s+([-0-9.E+]+)", stdout)}
        self.parts = []
        for k, (rgs, iv) in enumerate(inst):
            s = fits.open(spex / f"{rgs}_{iv}_spex.spo")["SPEX_SPECTRUM"].data
            lam = HC / (0.5 * (s["Lower_Energy"] + s["Upper_Energy"]))
            exp = s["Exposure_Time"]
            n_tot = np.round((s["Source_Rate"] + s["Back_Rate"]) * exp)
            bkg = s["Back_Rate"] * exp
            c = chan[k]
            # channels used by SPEX (present in the unbinned dump), matched by wavelength
            idx = np.searchsorted(-lam, -c[:, 0])  # lam is decreasing with channel (energy increasing)
            idx = np.clip(idx, 0, len(lam) - 1)
            alt = np.clip(idx - 1, 0, len(lam) - 1)
            idx = np.where(np.abs(lam[alt] - c[:, 0]) < np.abs(lam[idx] - c[:, 0]), alt, idx)
            if np.max(np.abs(lam[idx] - c[:, 0])) > 1e-3:
                raise RuntimeError(f"channel match failed for {rgs} {iv}")
            fac = bkg[idx] / c[:, 7]                      # dump units -> counts, per channel
            mu_src = c[:, 6] * fac
            src_chk = c[:, 3] * fac - (n_tot[idx] - bkg[idx])
            # bins: channels whose centre falls inside each obin bin of the real fit
            b = binned[k]
            lo, hi = b[:, 0] - b[:, 1], b[:, 0] + b[:, 1]
            binid = np.full(len(idx), -1)
            for j, (a, z) in enumerate(zip(lo, hi)):
                binid[(c[:, 0] >= a) & (c[:, 0] < z)] = j
            R, eg1, eg2 = read_res(spex / f"{rgs}_{iv}_spex.res")
            self.parts.append(dict(name=f"{rgs} {iv}", idx=idx, binid=binid, nbin=len(b), n=n_tot[idx], b=bkg[idx],
                                   mu=mu_src, fac=fac, exp=float(np.median(exp)), insnorm=insn.get(k + 1, 1.0),
                                   R=R[:, idx], eg1=eg1, eg2=eg2, srcchk=float(np.max(np.abs(src_chk))),
                                   area_g=np.asarray(R.sum(axis=1)).ravel(),   # all channels, masks ignored
                                   chan_lam=c[:, 0], chan_w=2 * c[:, 1]))
        # absorber transmission T(E) on a 0.05 eV grid (SPEX model with / without the hot absorbers; same for all
        # instruments), so line templates follow edges and the O I 23.5 A line instead of assuming T flat in a line
        tdir = jdir / "fast" / "trans"
        if (tdir / "abs.qdp").exists():
            ab, un = read_adum(tdir / "abs.qdp")[0], read_adum(tdir / "unabs.qdp")[0]
            # SPEX `plot adum` of a model writes column 4 as LOG10 of the flux (tested 2026-12-08), so the
            # transmission is 10**(log abs - log unabs); before this fix the ratio of the logs was used, which
            # overestimated T (e.g. O VII 2019 0.50 instead of 0.24) and so underestimated intrinsic line fluxes
            self.t_e, self.t_val = ab[:, 0], np.clip(10.0 ** (ab[:, 3] - un[:, 3]), 0.0, 1.0)
        else:
            self.t_e = None
        # per-bin arrays (concatenated over instruments)
        self.n_bin = np.concatenate([np.bincount(p["binid"][p["binid"] >= 0], p["n"][p["binid"] >= 0], p["nbin"])
                                     for p in self.parts])
        self.mu_bin = np.concatenate([np.bincount(p["binid"][p["binid"] >= 0],
                                                  (p["mu"] + p["b"])[p["binid"] >= 0], p["nbin"]) for p in self.parts])
        self.bkg_bin = np.concatenate([np.bincount(p["binid"][p["binid"] >= 0], p["b"][p["binid"] >= 0], p["nbin"])
                                       for p in self.parts])

    def fold(self, lam, flux, absorbed=True):
        """Counts per bin (concatenated over instruments) for a photon spectrum flux(lam) in ph m^-2 s^-1 A^-1 on a
        fine, increasing wavelength grid lam (A); same units and absorber treatment as templates() (whose unit is
        a 1 ph m^-2 s^-1 line), so fold() of a narrow Gaussian equals templates() of that line."""
        lam = np.asarray(lam, float)
        e_edges = HC / lam[::-1]                               # increasing energy at the grid points
        dl = np.gradient(lam)
        cum_ph = np.concatenate([[0.0], np.cumsum((flux * dl)[::-1])])   # photons below each energy point
        e_pts = np.concatenate([[e_edges[0]], e_edges])
        out = []
        for p in self.parts:
            g = np.interp(p["eg2"], e_pts, cum_ph) - np.interp(p["eg1"], e_pts, cum_ph)
            if absorbed and self.t_e is not None:
                g = g * np.interp(0.5 * (p["eg1"] + p["eg2"]), self.t_e, self.t_val)
            ch = (sparse.csr_matrix(g[None, :]) @ p["R"]).toarray().ravel() * p["exp"] * p["insnorm"]
            sel = p["binid"] >= 0
            out.append(np.bincount(p["binid"][sel], ch[sel], p["nbin"]))
        return np.concatenate(out)

    def templates(self, lams, vkms):
        """(n_lines x n_bins) counts per bin for a unit-flux Gaussian at each wavelength (relative scale only)."""
        out = []
        lams = np.asarray(lams, float)
        for p in self.parts:
            ch_all = []
            for c0 in range(0, len(lams), 64):           # chunks keep the (lines x groups) array small
                e0 = HC / lams[c0:c0 + 64]
                sig = np.maximum(e0 * vkms / C_KMS / 2.3548, 1e-9)
                frac = (ndtr((p["eg2"][None, :] - e0[:, None]) / sig[:, None])
                        - ndtr((p["eg1"][None, :] - e0[:, None]) / sig[:, None]))
                frac[frac < 1e-12] = 0.0
                if self.t_e is not None:                  # absorbed line: weight each energy group by T(E)
                    frac = frac * np.interp(0.5 * (p["eg1"] + p["eg2"]), self.t_e, self.t_val)[None, :]
                ch_all.append(np.asarray((sparse.csr_matrix(frac) @ p["R"]).todense()))
            ch = np.vstack(ch_all) * p["exp"] * p["insnorm"]
            sel = p["binid"] >= 0
            tb = np.zeros((len(lams), p["nbin"]))
            for j in range(len(lams)):
                tb[j] = np.bincount(p["binid"][sel], ch[j, sel], p["nbin"])
            out.append(tb)
        return np.concatenate(out, axis=1)


def cstat(n, mu):
    mu = np.maximum(mu, 1e-30)
    return 2 * np.sum(mu - n + np.where(n > 0, n * np.log(np.where(n > 0, n, 1) / mu), 0.0), axis=-1)


def fit_norms(n, mu0, T, iters=40):
    """Minimise C over one amplitude per template row (vectorised). Returns amplitudes and C."""
    a = np.zeros(T.shape[0])
    # safeguard: mu0 + a*t > 0 for all bins -> bounds on a
    with np.errstate(divide="ignore", invalid="ignore"):
        neg = np.where(T > 0, -mu0[None, :] / T, -np.inf).max(axis=1) * 0.999
        pos = np.where(T < 0, -mu0[None, :] / T, np.inf).min(axis=1) * 0.999
    for _ in range(iters):
        mu = mu0[None, :] + a[:, None] * T
        mu = np.maximum(mu, 1e-30)
        g = 2 * np.sum(T * (1 - n[None, :] / mu), axis=1)
        h = 2 * np.sum(T * T * n[None, :] / mu ** 2, axis=1)
        step = np.where(h > 0, -g / h, 0.0)
        a = np.clip(a + step, neg, pos)
        if np.all(np.abs(step) <= 1e-8 * (np.abs(a) + 1e-12)):
            break
    return a, cstat(n[None, :], mu0[None, :] + a[:, None] * T)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["validate", "simulate"])
    ap.add_argument("--nsim", type=int, default=1000)
    ap.add_argument("--widths", default="100,1000,3000")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--level-err", type=float, default=0.027, help="fractional 1-sigma of the continuum level")
    ap.add_argument("--ins-err", type=float, default=0.02, help="fractional scatter of instrument normalisations")
    args = ap.parse_args()
    S = Setup()
    jdir = REPO / "products" / "0865600201" / "rgs" / "spex" / "joint_Persistent_Shallow"
    print("max |source counts from dump - .spo| per channel:", [round(p["srcchk"], 3) for p in S.parts])
    c0 = cstat(S.n_bin, S.mu_bin)
    print(f"baseline C (python) = {c0:.2f}   [SPEX 1234.91]   bins {len(S.n_bin)}")
    grid = np.round(np.arange(7.02, 27.99, 0.02), 4)
    widths = [int(w) for w in args.widths.split(",")]
    if args.mode == "validate":
        for v in widths:
            f = jdir / "scan" / f"scan_{v}kms.csv"
            T = S.templates(grid, v)
            a, c = fit_norms(S.n_bin, S.mu_bin, T)
            dc = c0 - c
            np.savetxt(jdir / "fast" / f"fast_scan_{v}kms.csv", np.c_[grid, dc, a], delimiter=",",
                       header="lambda_A,dC,amp", comments="")
            if f.exists():
                d = np.genfromtxt(f, delimiter=",", names=True, dtype=None, encoding=None)
                m = {round(float(x), 3): y for x, y in zip(d["lambda_A"], d["dC"])}
                sp = np.array([m.get(round(float(x), 3), np.nan) for x in grid])
                ok = np.isfinite(sp)
                diff = dc[ok] - sp[ok]
                sgn = np.mean(np.sign(a[ok]) == np.where(d["sign"] == "em", 1, -1)[:ok.sum()]) if ok.sum() == len(d) else np.nan
                print(f"{v:5d} km/s: SPEX vs fast dC  median|diff| {np.median(np.abs(diff)):.3f}  95% {np.percentile(np.abs(diff), 95):.3f}"
                      f"  max {np.max(np.abs(diff)):.3f}  corr {np.corrcoef(dc[ok], sp[ok])[0, 1]:.4f}  max dC SPEX {np.nanmax(sp):.2f} fast {dc.max():.2f}")
            else:
                print(f"{v:5d} km/s: no SPEX scan to compare; fast max dC {dc.max():.2f} at {grid[np.argmax(dc)]:.2f} A")
        return
    rng = np.random.default_rng(args.seed)
    Ts = {v: S.templates(grid, v) for v in widths}
    # near-mask-edge flags from the SPEX scan (same grid): maxima are stored with and without those positions
    import csv
    ef = {round(float(r["lambda_A"]), 3): int(r["near_mask_edge"])
          for r in csv.DictReader(open(jdir / "scan" / "scan_100kms.csv"))}
    edge = np.array([ef.get(round(float(x), 3), 0) for x in grid], bool)
    # per-instrument bin slices; source part of the baseline model
    edges = np.cumsum([0] + [p["nbin"] for p in S.parts])
    sl = [slice(a, b) for a, b in zip(edges[:-1], edges[1:])]
    src = S.mu_bin - S.bkg_bin
    out = []
    for i in range(args.nsim):
        # truth: continuum level drawn from its fit error (pow norm 1.053 +- 0.029), and each instrument's
        # normalisation scattered by 2% (cross-calibration freedom of the real fit)
        truth = S.bkg_bin.copy()
        lvl = rng.normal(1.0, args.level_err)
        for k, s_ in enumerate(sl):
            truth[s_] += src[s_] * lvl * (1.0 if k == 0 else rng.normal(1.0, args.ins_err))
        n = rng.poisson(truth).astype(float)
        # refit each instrument's scale on the fake (as the real continuum level and normalisations were fitted)
        mu_fit = S.bkg_bin.copy()
        for s_ in sl:
            sc = 1.0
            for _ in range(30):
                mu = np.maximum(sc * src[s_] + S.bkg_bin[s_], 1e-30)
                g = np.sum(src[s_] * (1 - n[s_] / mu))
                h = np.sum(src[s_] ** 2 * n[s_] / mu ** 2)
                step = -g / h
                sc += step
                if abs(step) < 1e-10:
                    break
            mu_fit[s_] += sc * src[s_]
        cb = cstat(n, mu_fit)
        rec = {}
        for v, T in Ts.items():
            a, c = fit_norms(n, mu_fit, T)
            dc = cb - c
            for sgn, m0 in (("em", a > 0), ("abs", a < 0)):
                for tag, m in (("", m0), ("_noedge", m0 & ~edge)):
                    x = np.sort(dc[m])[::-1] if m.any() else np.zeros(3)
                    x = np.r_[x, np.zeros(3)]
                    # [max, 2nd, 3rd, n(dC>=9), n(dC>=16)]
                    rec[f"{v}_{sgn}{tag}"] = [float(x[0]), float(x[1]), float(x[2]),
                                              int((dc[m] >= 9).sum()), int((dc[m] >= 16).sum())]
        out.append(rec)
        if (i + 1) % 100 == 0:
            print(f"  {i + 1} simulations", flush=True)
    (jdir / "fast" / f"sims_seed{args.seed}_n{args.nsim}.json").write_text(json.dumps(out))


if __name__ == "__main__":
    main()
