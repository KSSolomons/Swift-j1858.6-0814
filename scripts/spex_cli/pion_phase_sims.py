#!/usr/bin/env python
"""Significance of the 2020 single-phase pion hints: noise-only simulations of the lines-only pion fit.

The lines-only pion fit (pion_emission_fit.py) on single 2020 phases gave ΔC 12.2 in Shallow (log ξ 0.75,
n 1e10, +700 km/s), 6.8 in Persistent and 5.7 in Dipping. Is 12.2 more than noise gives over the same search
(grid in log ξ, N_H, n; velocity -1500..+1500 km/s; amplitude >= 0)?

- Templates: every grid spectrum (lines only) at every velocity, folded ONCE per setup. They do not depend on
  the data, so a fake needs only the amplitude fits (F.fit_norms, vectorised over templates).
- Fakes: Poisson draws from the frozen-continuum baseline of each spectrum (the same null as the fit). Each
  spectrum's continuum scale is refitted on the fake before the search, as in the Phase C simulations.
  Persistent + Shallow (orders 1 + 2) and Dipping (order 1) are drawn independently.
- Statistics per fake: the maximum emission-only ΔC in P, S, PS (P + S joint), D_abs and D_unabs.
  p_S: fraction of fakes with max ΔC(S) >= the observed S value.
  p_any: fraction with the maximum over all five subsets >= the observed S value (the search as run).

Modes:
  simulate --nsim N --seed K [--nproc 12]   writes phase_sims/sims_seed<K>_n<N>.npz
  significance                              combines all sims, writes phase_sims/significance.json
"""
from __future__ import annotations

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.ndimage import median_filter
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fast_line_scan as F  # noqa: E402
import pion_emission_fit as P  # noqa: E402

GRID = F.REPO / "products" / "0865600201" / "phase_d" / "pion_2020" / "pion_grid.npz"
OUT = GRID.parent / "phase_sims"
SUBSETS = ["P", "S", "PS", "D_abs", "D_unabs"]


_W = {}


def _bank_init(name):
    g = np.load(GRID)
    lam, flux = g["lam"], g["flux"]
    flux = flux - median_filter(flux, size=(1, 1, 1, int(P.LINES_ONLY_A / np.median(np.diff(lam))) | 1))
    _W.update(lam=lam, fl=flux.reshape(-1, len(lam)), S=P.setup(name))


def _bank_v(v):
    return np.array([_W["S"].fold(_W["lam"] * (1 + v / P.C_KMS), f) for f in _W["fl"]])


def bank(name, nproc=4):
    """Templates (velocity-major, as pion_emission_fit) folded through one setup, in parallel over velocity."""
    with ProcessPoolExecutor(nproc, initializer=_bank_init, initargs=(name,)) as ex:
        return np.concatenate(list(ex.map(_bank_v, P.VGRID)))


def build():
    ps = P.setup("2020_o12")
    sel = {k: np.concatenate([np.arange(a, b) for (a, b), q in zip(edges(ps), ps.parts) if q["name"].endswith(iv)])
           for k, iv in (("P", "Persistent"), ("S", "Shallow"))}
    d_abs, d_unabs = P.setup("2020D_abs"), P.setup("2020D_unabs")
    cache = OUT / "banks.npz"                         # folded templates: slow to build, shared by the workers
    if cache.exists() and cache.stat().st_mtime > GRID.stat().st_mtime:
        z = np.load(cache)
        T = {k: z[k] for k in ("T_ps", "T_dabs", "T_dunabs")}
    else:
        T = dict(T_ps=bank("2020_o12"), T_dabs=bank("2020D_abs"), T_dunabs=bank("2020D_unabs"))
        OUT.mkdir(parents=True, exist_ok=True)
        np.savez(cache, **T)
    return dict(ps=ps, d=d_abs, sel=sel, **T)


def edges(S):
    e = np.cumsum([0] + [q["nbin"] for q in S.parts])
    return list(zip(e[:-1], e[1:]))


def refit_scales(S, n):
    """Continuum (source) scale per spectrum refitted to the fake by C-stat; background fixed."""
    src = S.mu_bin - S.bkg_bin
    mu = S.bkg_bin.copy()
    for a, b in edges(S):
        s_, n_, b_ = src[a:b], n[a:b], S.bkg_bin[a:b]
        sc = 1.0
        for _ in range(30):
            m = np.maximum(sc * s_ + b_, 1e-30)
            step = -np.sum(s_ * (1 - n_ / m)) / np.sum(s_ ** 2 * n_ / m ** 2)
            sc += step
            if abs(step) < 1e-10:
                break
        mu[a:b] += sc * s_
    return mu


def max_dc(n, mu, T):
    a, c = F.fit_norms(n, mu, T)
    return float(np.max(np.where(a > 0, F.cstat(n, mu) - c, 0.0)))


def stats(B, n_ps, mu_ps, n_d, mu_d):
    out = {}
    for k in ("P", "S"):
        s = B["sel"][k]
        out[k] = max_dc(n_ps[s], mu_ps[s], B["T_ps"][:, s])
    out["PS"] = max_dc(n_ps, mu_ps, B["T_ps"])
    out["D_abs"] = max_dc(n_d, mu_d, B["T_dabs"])
    out["D_unabs"] = max_dc(n_d, mu_d, B["T_dunabs"])
    return out


_B = None


def _init():
    global _B
    _B = build()


def _one(seed):
    rng = np.random.default_rng(seed)
    ps, d = _B["ps"], _B["d"]
    n_ps = rng.poisson(ps.mu_bin).astype(float)
    n_d = rng.poisson(d.mu_bin).astype(float)
    return stats(_B, n_ps, refit_scales(ps, n_ps), n_d, refit_scales(d, n_d))


def simulate(nsim, seed, nproc):
    OUT.mkdir(parents=True, exist_ok=True)
    build()                                           # fold the templates once (cached) before the workers start
    seeds = [seed * 1_000_000 + k for k in range(nsim)]
    res = []
    with ProcessPoolExecutor(nproc, initializer=_init) as ex:
        for k, r in enumerate(ex.map(_one, seeds, chunksize=4), 1):
            res.append([r[s] for s in SUBSETS])
            if k % 50 == 0:
                print(f"  {k}/{nsim}", flush=True)
    np.savez(OUT / f"sims_seed{seed}_n{nsim}.npz", dc=np.array(res), subsets=SUBSETS)


def significance():
    B = build()
    obs = stats(B, B["ps"].n_bin, B["ps"].mu_bin, B["d"].n_bin, B["d"].mu_bin)
    sims = np.concatenate([np.load(f)["dc"] for f in sorted(OUT.glob("sims_seed*_n*.npz"))])
    nsim = len(sims)
    res = {"observed": obs, "n_sims": nsim, "subsets": SUBSETS, "percentiles_50_90_99": {}}
    for j, s in enumerate(SUBSETS):
        res["percentiles_50_90_99"][s] = list(np.percentile(sims[:, j], [50, 90, 99]))
    mx = sims.max(axis=1)
    res["percentiles_50_90_99"]["any"] = list(np.percentile(mx, [50, 90, 99]))
    k_s = int(np.sum(sims[:, SUBSETS.index("S")] >= obs["S"]))
    k_any = int(np.sum(mx >= obs["S"]))
    res["p_S"] = (k_s + 1) / (nsim + 1)
    res["p_any"] = (k_any + 1) / (nsim + 1)
    (OUT / "significance.json").write_text(json.dumps(res, indent=1))
    print("observed max dC: " + ", ".join(f"{s} {obs[s]:.2f}" for s in SUBSETS))
    for s, v in res["percentiles_50_90_99"].items():
        print(f"  noise max dC {s:8s} 50/90/99%: " + " / ".join(f"{x:.1f}" for x in v))
    for lab, p, k in (("Shallow alone", res["p_S"], k_s), ("any phase", res["p_any"], k_any)):
        print(f"p ({lab}) = {p:.4f} ({k}/{nsim}) -> {norm.isf(p):.1f} sigma")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["simulate", "significance"])
    ap.add_argument("--nsim", type=int, default=500)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--nproc", type=int, default=12)
    a = ap.parse_args()
    if a.mode == "simulate":
        simulate(a.nsim, a.seed, a.nproc)
    else:
        significance()


if __name__ == "__main__":
    main()
