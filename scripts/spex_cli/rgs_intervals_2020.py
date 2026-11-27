#!/usr/bin/env python
"""2020 RGS lines interval by interval and together: Persistent, Shallow, Dipping, P+S and P+S+D.

Why: the 2020 line results so far use Persistent + Shallow only (49 of 85 ks). The dips add 29 ks with little
continuum. If the line emitter lies outside the dip absorber (extended disc atmosphere / wind), dips add line counts
at almost no continuum cost; if it is covered, they add nothing. The 2019 comparison spectra are unfiltered.

Baselines (all frozen; no refit here):
  * Persistent + Shallow: the joint baseline (joint_Persistent_Shallow; pn continuum, RGS scale, N_H, norms).
  * Dipping: the RGS dip fit with the pn M2 absorber frozen (Dipping/absorber/pnM2: neutral partial coverer
    f = 0.67 + xabs log xi 1.45; fitted scale, local N_H, RGS2/RGS1), staged as joint_Dipping/ for the fast code.
Line templates fold a Gaussian through each spectrum's response times a transmission T(E):
  * Persistent/Shallow: Galactic + persistent local column (as before).
  * Dipping, variant "abs":   the full dip absorber (line emitter behind the absorber, like the continuum).
  * Dipping, variant "unabs": the Persistent/Shallow T (line emitter outside the dip absorber).
Subsets (line amplitude shared within a subset): P, S, D_abs, D_unabs, PS, PSD_abs, PSD_unabs.

Modes:
  stage        build joint_Dipping/ (frozen batch, per-channel dump, transmission dumps)
  check        fast C vs SPEX for both baselines
  lines        targeted lines (Buisson et al. 2019 set, at their velocity and at rest; FWHM 100, 1000 km/s):
               flux, 90% interval, Delta C per subset; consistency of one flux across P, S, D; abs vs unabs
  scan         blind scans per subset (7-28 A, 100/1000/3000 km/s)
  simulate     noise-only simulations: one fake of all six spectra per draw, every subset scanned on it
  significance global p of each subset's peaks
Output: products/0865600201/rgs/spex/intervals/
"""
from __future__ import annotations

import argparse
import csv
import json
import shutil
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2, norm as normal

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fast_line_scan as F  # noqa: E402
import rgs_2019_check as R19  # noqa: E402  (run_spex, line set)

REPO = F.REPO
OBSID = "0865600201"
SPEX = REPO / "products" / OBSID / "rgs" / "spex"
JPS = SPEX / "joint_Persistent_Shallow"
JD = SPEX / "joint_Dipping"
DIPFIT = SPEX / "Dipping" / "absorber" / "pnM2"
OUT = SPEX / "intervals"
WIDTHS = (100, 1000, 3000)
DCHI = 2.706
C_KMS = F.C_KMS
SUBSETS = ["P", "S", "D_abs", "D_unabs", "PS", "PSD_abs", "PSD_unabs"]
LINES = [("N VII Lya", 24.78, 650.0), ("O VIII Lya", 18.97, 400.0), ("O VII r", 21.60, 450.0),
         ("O VII i", 21.80, 450.0), ("O VII f", 22.10, 450.0)]


# ----------------------------------------------------------------------------------------------------------- stage
def stage():
    (JD / "baseline").mkdir(parents=True, exist_ok=True)
    for f in ("rgs_data.qdp", "stdout.txt", "summary.json", "fit.com"):
        shutil.copyfile(DIPFIT / f, JD / "baseline" / f)
    summ = json.loads((DIPFIT / "summary.json").read_text())
    ins2 = float([ln.split()[6] for ln in (DIPFIT / "stdout.txt").read_text().splitlines()
                  if ln.strip().startswith("Instrument     2 region    1 has norm")][-1])
    fit = (DIPFIT / "fit.com").read_text().splitlines()
    body = fit[1:fit.index("fit stat cstat")]
    frozen = body + [f"par 1 5 norm v {summ['pow_norm']['value']}", "par 1 5 norm stat frozen",
                     f"par 1 2 nh v {summ['loc_nh']['value']}", "par 1 2 nh stat frozen",
                     f"par -2 1 norm v {ins2}", "par -2 1 norm stat frozen", "fit stat cstat", "calc"]
    (JD / "baseline" / "frozen.com").write_text("\n".join(frozen) + "\n")
    # per-channel dump (no obin), as fast/chan_dump.com of the joint baseline
    chan = [ln for ln in frozen if not ln.startswith("obin")]
    chan += ["plot dev null", "plot type data", "plot ux a", "plot adum chan overwrite", "quit"]
    (JD / "fast").mkdir(parents=True, exist_ok=True)
    R19.run_spex(chan, JD / "fast" / "chan_run")
    shutil.move(str(JD / "fast" / "chan_run" / "chan.qdp"), str(JD / "fast" / "chan.qdp"))
    # transmission: model with all absorbers, then with every absorber column set to zero
    tr = frozen + ["plot dev null", "plot type model", "plot ux kev", "plot adum abs overwrite"]
    for sec in (1, 2):
        tr += [f"par {sec} 1 nh v 0", f"par {sec} 2 nh v 0", f"par {sec} 3 nh v 0"]
    tr += ["calc", "plot adum unabs overwrite", "quit"]
    R19.run_spex(tr, JD / "fast" / "trans")
    print("staged", JD, sorted(p.name for p in (JD / "fast" / "trans").glob("*.qdp")))


# ---------------------------------------------------------------------------------------------------- combination
class Combined:
    """P+S (4 spectra) and Dipping (2 spectra) baselines side by side; templates per variant."""

    def __init__(self):
        self.ps = F.Setup()
        self.d = F.Setup(joint="joint_Dipping", inst=[("rgs1", "Dipping"), ("rgs2", "Dipping")])
        self.d_t = (self.d.t_e, self.d.t_val)
        self.n = np.r_[self.ps.n_bin, self.d.n_bin]
        self.mu = np.r_[self.ps.mu_bin, self.d.mu_bin]
        self.bkg = np.r_[self.ps.bkg_bin, self.d.bkg_bin]
        lab = []
        for p in self.ps.parts + self.d.parts:
            lab += [p["name"].split()[1][0]] * p["nbin"]      # P, S or D per bin
        self.lab = np.array(lab)
        self.part = np.concatenate([np.full(p["nbin"], k) for k, p in enumerate(self.ps.parts + self.d.parts)])
        self.names = [p["name"] for p in self.ps.parts + self.d.parts]

    def templates(self, lams, v, variant):
        t_ps = self.ps.templates(lams, v)
        if variant == "unabs":
            self.d.t_e, self.d.t_val = self.ps.t_e, self.ps.t_val
        else:
            self.d.t_e, self.d.t_val = self.d_t
        t_d = self.d.templates(lams, v)
        self.d.t_e, self.d.t_val = self.d_t
        return np.concatenate([t_ps, t_d], axis=1)

    def mask(self, subset):
        key = subset.split("_")[0]
        return np.isin(self.lab, list(key))


def variant_of(subset):
    return "unabs" if subset.endswith("unabs") else "abs"


def interval90(n, mu0, t):
    a, c = F.fit_norms(n, mu0, t[None, :])
    a, cb = float(a[0]), float(c[0])
    f = lambda x: F.cstat(n, mu0 + x * t) - (cb + DCHI)  # noqa: E731
    step = max(abs(a), 1e-4)
    hi = a + step
    while f(hi) < 0:
        step *= 2
        hi = a + step
    a_hi = brentq(f, a, hi)
    with np.errstate(divide="ignore"):
        a_min = np.max(np.where(t > 0, -mu0 / t, -np.inf)) * 0.999999
    a_lo = a_min if f(a_min) < 0 else brentq(f, a_min, a)
    return a, a_lo, a_hi, cb


# ----------------------------------------------------------------------------------------------------------- check
def check():
    X = Combined()
    for name, S, ref in (("P+S", X.ps, json.loads((JPS / "baseline" / "summary.json").read_text())["C"]),
                         ("Dipping", X.d, json.loads((JD / "baseline" / "summary.json").read_text())["C"])):
        print(f"{name:8s} fast C {F.cstat(S.n_bin, S.mu_bin):8.2f}   SPEX {ref:8.2f}   bins {len(S.n_bin)}   "
              f"max|src dump - spo| {max(p['srcchk'] for p in S.parts):.3f}")
    HC = F.HC
    for lam in (18.97, 21.83, 24.84):
        e = HC / lam
        print(f"  T({lam} A): P/S {np.interp(e, X.ps.t_e, X.ps.t_val):.3f}   dip absorber {np.interp(e, *X.d_t):.3f}")
    for s in ("P", "S", "D_abs"):
        m = X.mask(s)
        print(f"  {s:6s} bins {m.sum():5d}  counts {X.n[m].sum():8.0f}  bkg {X.bkg[m].sum():8.0f}")


# ----------------------------------------------------------------------------------------------------------- lines
def lines():
    X = Combined()
    OUT.mkdir(parents=True, exist_ok=True)
    out = []
    print(f"{'line':11s} {'v':>5s} {'FWHM':>5s} | " + " | ".join(f"{s:>21s}" for s in SUBSETS)
          + " | consistency P,S,D (abs/unabs) | unabs-abs dC")
    for name, lam0, v19 in LINES:
        for v in (v19, 0.0):
            for w in (100, 1000):
                lam = lam0 * (1 + v / C_KMS)
                T = {var: X.templates([lam], w, var)[0] for var in ("abs", "unabs")}
                rec = {"line": name, "lambda_A": lam, "v_kms": v, "fwhm_kms": w, "subsets": {}}
                cells = []
                for s in SUBSETS:
                    m = X.mask(s)
                    t = T[variant_of(s)][m]
                    if t.max() <= 0:
                        cells.append(f"{'--':>21s}")
                        continue
                    n, mu0 = X.n[m], X.mu[m]
                    a, lo, hi, cb = interval90(n, mu0, t)
                    dc = F.cstat(n, mu0) - cb
                    rec["subsets"][s] = {"flux_1e-6": a * 1e2, "lo90_1e-6": lo * 1e2, "hi90_1e-6": hi * 1e2,
                                         "dC": dc, "C_best": cb}
                    cells.append(f"{a * 1e2:+5.1f} [{lo * 1e2:+5.1f},{hi * 1e2:+5.1f}] {dc:4.1f}")
                # consistency: one flux for P, S, D vs a separate flux per interval (2 dof)
                cons = {}
                for var in ("abs", "unabs"):
                    sub = f"PSD_{var}"
                    if sub not in rec["subsets"]:
                        continue
                    sep = sum(rec["subsets"][k]["C_best"] for k in ("P", "S", f"D_{var}") if k in rec["subsets"])
                    shared = rec["subsets"][sub]["C_best"]
                    k_used = sum(k in rec["subsets"] for k in ("P", "S", f"D_{var}"))
                    d = shared - sep
                    cons[var] = {"dC": d, "dof": k_used - 1, "p": float(chi2.sf(max(d, 0), k_used - 1))}
                rec["consistency_PSD"] = cons
                pref = (rec["subsets"]["PSD_abs"]["C_best"] - rec["subsets"]["PSD_unabs"]["C_best"]
                        if "PSD_abs" in rec["subsets"] and "PSD_unabs" in rec["subsets"] else np.nan)
                rec["unabs_minus_abs_preference_dC"] = pref
                out.append(rec)
                cs = " / ".join(f"p {cons[k]['p']:.2f}" for k in ("abs", "unabs") if k in cons)
                print(f"{name:11s} {v:+5.0f} {w:5d} | " + " | ".join(cells) + f" | {cs:>28s} | {pref:+6.2f}")
    (OUT / "lines.json").write_text(json.dumps(out, indent=1))
    print("cells: flux [90%] (1e-6 ph/cm2/s, absorber-corrected) dC.  unabs-abs dC > 0: dips prefer an UNabsorbed line")


# ------------------------------------------------------------------------------------------------------------ scan
def grid():
    return np.round(np.arange(7.02, 27.99, 0.02), 4)


def edges():
    ef = {round(float(r["lambda_A"]), 3): int(r["near_mask_edge"]) for r in csv.DictReader(open(JPS / "scan" / "scan_100kms.csv"))}
    return np.array([ef.get(round(float(x), 3), 0) for x in grid()], bool)


def all_templates(X):
    g = grid()
    return {(v, var): X.templates(g, v, var) for v in WIDTHS for var in ("abs", "unabs")}


def scan():
    X = Combined()
    g, edge = grid(), edges()
    Ts = all_templates(X)
    OUT.mkdir(parents=True, exist_ok=True)
    summ = {}
    for s in SUBSETS:
        m = X.mask(s)
        c0 = F.cstat(X.n[m], X.mu[m])
        for v in WIDTHS:
            T = Ts[(v, variant_of(s))][:, m]
            ok = T.max(axis=1) > 0
            a = np.zeros(len(g))
            dc = np.zeros(len(g))
            aa, cc = F.fit_norms(X.n[m], X.mu[m], T[ok])
            a[ok], dc[ok] = aa, c0 - cc
            np.savetxt(OUT / f"scan_{s}_{v}kms.csv", np.c_[g, dc, a, edge], delimiter=",",
                       header="lambda_A,dC,amp,near_mask_edge", comments="", fmt=["%.3f", "%.4f", "%.5e", "%d"])
            top = np.argsort(-dc)[:3]
            summ[f"{s}_{v}"] = [(float(g[i]), float(dc[i]), "em" if a[i] > 0 else "abs", bool(edge[i])) for i in top]
        print(f"{s:10s} " + "  ".join(f"{v}: " + ", ".join(f"{l:.2f}A {d:.1f}{e[0]}" for l, d, e, _ in summ[f'{s}_{v}'][:2])
                                      for v in WIDTHS))
    (OUT / "scan_summary.json").write_text(json.dumps(summ, indent=1))


# -------------------------------------------------------------------------------------------------------- simulate
def simulate(nsim, seed, save_dir, level_err=0.027, ins_err=0.02):
    X = Combined()
    rng = np.random.default_rng(seed)
    edge = edges()
    Ts = all_templates(X)
    masks = {s: X.mask(s) for s in SUBSETS}
    src = X.mu - X.bkg
    parts = [np.where(X.part == k)[0] for k in range(len(X.names))]
    out = []
    for i in range(nsim):
        # one continuum level for P+S (the joint fit's pow norm) and one for the dips (their own scale fit), plus
        # per-spectrum normalisation scatter; refit every spectrum's scale on the fake
        truth = X.bkg.copy()
        lvl = {"PS": rng.normal(1.0, level_err), "D": rng.normal(1.0, 0.062)}   # dip scale error 0.0577/0.933
        for k, idx in enumerate(parts):
            g = "D" if X.lab[idx[0]] == "D" else "PS"
            truth[idx] += src[idx] * lvl[g] * (1.0 if k in (0, 4) else rng.normal(1.0, ins_err))
        n = rng.poisson(truth).astype(float)
        mu_fit = X.bkg.copy()
        for idx in parts:
            sc = 1.0
            for _ in range(30):
                mu = np.maximum(sc * src[idx] + X.bkg[idx], 1e-30)
                gg = np.sum(src[idx] * (1 - n[idx] / mu))
                h = np.sum(src[idx] ** 2 * n[idx] / mu ** 2)
                step = -gg / h
                sc += step
                if abs(step) < 1e-10:
                    break
            mu_fit[idx] += sc * src[idx]
        rec = {}
        for s, m in masks.items():
            cb = F.cstat(n[m], mu_fit[m])
            for v in WIDTHS:
                T = Ts[(v, variant_of(s))][:, m]
                ok = T.max(axis=1) > 0
                a, c = F.fit_norms(n[m], mu_fit[m], T[ok])
                dc = cb - c
                e = edge[ok]
                for sgn, m0 in (("em", a > 0), ("abs", a < 0)):
                    for tag, mm in (("", m0), ("_noedge", m0 & ~e)):
                        rec[f"{s}|{v}_{sgn}{tag}"] = float(dc[mm].max()) if mm.any() else 0.0
        out.append(rec)
        if (i + 1) % 25 == 0:
            print(f"  {i + 1} simulations", flush=True)
            (Path(save_dir) / f"sims_seed{seed}_n{nsim}.json").write_text(json.dumps(out))
    (Path(save_dir) / f"sims_seed{seed}_n{nsim}.json").write_text(json.dumps(out))


def significance(sim_dir):
    sims = []
    for f in sorted(Path(sim_dir).glob("sims_seed*_n*.json")):
        sims += json.loads(f.read_text())
    print(f"{len(sims)} noise-only simulations (each scanned in every subset)")
    res = {"n_sims": len(sims), "subsets": {}}
    for s in SUBSETS:
        keys = [f"{s}|{v}_{sg}" for v in WIDTHS for sg in ("em", "abs")]
        m_all = np.array([max(x[k] for k in keys) for x in sims])
        rows = []
        for v in WIDTHS:
            d = np.genfromtxt(OUT / f"scan_{s}_{v}kms.csv", delimiter=",", names=True)
            for sg, sel in (("em", d["amp"] > 0), ("abs", d["amp"] < 0)):
                if not sel.any():
                    continue
                k = np.argmax(np.where(sel, d["dC"], -np.inf))
                dc = float(d["dC"][k])
                same = np.array([x[f"{s}|{v}_{sg}"] for x in sims])
                p_same = (np.sum(same >= dc) + 1) / (len(sims) + 1)
                p_all = (np.sum(m_all >= dc) + 1) / (len(sims) + 1)
                rows.append({"width": v, "sign": sg, "lambda_A": float(d["lambda_A"][k]), "dC": dc,
                             "edge": bool(d["near_mask_edge"][k]), "p_same": p_same, "p_whole": p_all,
                             "z_whole": float(normal.isf(p_all))})
        best = min(rows, key=lambda r: r["p_whole"])
        res["subsets"][s] = {"noise_max_99": float(np.percentile(m_all, 99)), "peaks": rows, "best": best}
        print(f"{s:10s} noise max 99% {np.percentile(m_all, 99):5.1f} | best peak {best['lambda_A']:6.2f} A "
              f"{best['width']:4d} km/s {best['sign']:3s} dC {best['dC']:5.1f}{' (edge)' if best['edge'] else ''}"
              f"  p_whole {best['p_whole']:.3f} [{best['z_whole']:.1f} sig]")
    (OUT / "global_significance.json").write_text(json.dumps(res, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["stage", "check", "lines", "scan", "simulate", "significance"])
    ap.add_argument("--nsim", type=int, default=250)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--save-dir", default=str(Path.home() / "swift_runs" / "intervals_sims"))
    a = ap.parse_args()
    Path(a.save_dir).mkdir(parents=True, exist_ok=True)
    {"stage": stage, "check": check, "lines": lines, "scan": scan}.get(a.mode, lambda: None)()
    if a.mode == "simulate":
        simulate(a.nsim, a.seed, a.save_dir)
    elif a.mode == "significance":
        significance(a.save_dir)


if __name__ == "__main__":
    main()
