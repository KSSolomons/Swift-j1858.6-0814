#!/usr/bin/env python
"""Phase B5 XSPEC cross-check: Persistent continuum + absorber ladder (mirror of scripts/spex_cli/absorber_fit.py).

Step 1 (always): fit pn Persistent with
    TBabs(gal, frozen) * TBabs(loc) * (bbodyrad + powerlaw)
  -> the XSPEC counterpart of the SPEX B1 fit; written to pn/xspec/Persistent/continuum.json.
Step 2: for each --intervals entry, freeze that continuum (shape AND normalisation) and fit
    M0: TBabs(gal) * TBabs(loc)                       * (bbodyrad + powerlaw)
    M1: TBabs(gal) * TBpcf(loc nH, pcf)               * (bbodyrad + powerlaw)
    M2: TBabs(gal) * TBpcf(loc) * zxipcf(nH, xi, cvr) * (bbodyrad + powerlaw)
  Each model is fitted from a grid of start values and the best fit kept (local minima were a real
  problem in the SPEX runs). 1-sigma errors use delta-stat = 1.

Differences from SPEX to keep in mind when comparing:
  * abundances lpgp (Lodders+09 proto-solar, SPEX default) and TBabs cross-sections vs SPEX `hot` at 1e-6 keV;
  * zxipcf uses a fixed Gamma=2.2 ionising SED and its own XSTAR grid, SPEX xabs uses its default SED, so
    log xi and N_H of the ionised absorber are not expected to agree exactly;
  * statistic: W-stat (XSPEC cstat with a background file) vs SPEX C-stat with subtracted background.
Expected statistic: <C> and its rms from Kaastra (2017) per-bin Poisson expectations, using the
total predicted counts (source model + scaled background) per grouped bin.

Run with HEASoft initialised:  source $CONDA_PREFIX/etc/conda/activate.d/heainit.sh  (CONDA_PREFIX=.../envs/henv)
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
from pathlib import Path

import numpy as np
from scipy.stats import poisson

REPO = Path(__file__).resolve().parents[2]
GAL_NH = 0.183  # 1e22 cm^-2 (HI4PI, same as SPEX 1.83e-3 x 1e28 m^-2)

import xspec  # noqa: E402

xspec.Xset.chatter = 0
xspec.Xset.logChatter = 10
xspec.Xset.abund = "lpgp"
xspec.Fit.statMethod = "cstat"
xspec.Fit.query = "yes"
xspec.Fit.nIterations = 1000

FREE_NORM = False  # set by --free-norm: one overall continuum scale free (bb norm tied to pow norm)

EXPR = {"CONT": "TBabs*TBabs*(bbodyrad+powerlaw)",
        "M0": "TBabs*TBabs*(bbodyrad+powerlaw)",
        "M1": "TBabs*TBpcf*(bbodyrad+powerlaw)",
        "M2": "TBabs*TBpcf*zxipcf*(bbodyrad+powerlaw)"}


def load(spec_dir: Path, interval: str, emin: float, emax: float):
    xspec.AllData.clear()
    xspec.AllModels.clear()
    os.chdir(spec_dir)
    s = xspec.Spectrum(f"pn_source_{interval}_grp.pha")
    s.response = f"pn_rmf_{interval}.rmf"
    s.response.arf = f"pn_arf_{interval}.arf"
    s.background = f"pn_bkg_{interval}.fits"
    s.ignore(f"**-{emin} {emax}-**")
    xspec.AllData.ignore("bad")
    return s


def pidx(m):
    """Map (component name, parameter name) -> global parameter index."""
    out, k = {}, 1
    for c in m.componentNames:
        comp = getattr(m, c)
        for pn in comp.parameterNames:
            out[(c, pn)] = k
            k += 1
    return out


def expected_c(mu):
    """Kaastra (2017) expected C and its rms for Poisson bins with mean mu (summed over bins)."""
    ec, vc = 0.0, 0.0
    for m in mu:
        m = max(m, 1e-12)
        n = np.arange(0, int(m + 12 * np.sqrt(m) + 30))
        p = poisson.pmf(n, m)
        c = 2 * (m - n + np.where(n > 0, n * np.log(np.where(n > 0, n, 1) / m), 0.0))
        e = np.sum(p * c)
        ec += e
        vc += np.sum(p * c * c) - e * e
    return ec, np.sqrt(vc)


def predicted_counts(s, m):
    """Total predicted counts per noticed grouped bin: folded source model + scaled background."""
    exp = s.exposure
    src = np.array(m.folded(1)) * exp
    bkg_rate = np.array(s.background.values)  # already scaled to the source region, per noticed bin
    return src + bkg_rate * exp


def stat_summary(s, m):
    st = xspec.Fit.statistic
    mu = predicted_counts(s, m)
    ec, erms = expected_c(mu)
    return {"stat": st, "dof": xspec.Fit.dof, "nbins": len(mu), "C_expected": ec, "C_expected_rms": erms,
            "sigma": (st - ec) / erms if erms > 0 else None}


def fit_persistent(spec_dir, out_dir, emin, emax):
    s = load(spec_dir, "Persistent", emin, emax)
    m = xspec.Model(EXPR["CONT"])
    m.setPars({1: f"{GAL_NH} -1", 2: "0.06", 3: "0.65", 4: "4.0", 5: "1.5", 6: "5e-3"})
    xspec.Fit.perform()
    xspec.Fit.perform()
    res = stat_summary(s, m)
    xspec.Fit.error("maximum 50 1.0 2-6")
    names = {2: "loc_nh", 3: "bb_kT", 4: "bb_norm", 5: "pow_gamma", 6: "pow_norm"}
    for i, nm in names.items():
        p = m(i)
        res[nm] = {"value": p.values[0], "lo": p.error[0], "hi": p.error[1], "flag": p.error[2]}
    # bb test: drop the blackbody
    m(4).values = 0
    m(4).frozen = True
    m(3).frozen = True
    xspec.Fit.perform()
    res["stat_no_bb"] = xspec.Fit.statistic
    (out_dir / "continuum.json").write_text(json.dumps(res, indent=1))
    return res


def build(model, cont):
    m = xspec.Model(EXPR[model])
    ix = pidx(m)
    m(1).values = GAL_NH
    m(1).frozen = True
    bb, pw = "bbodyrad", "powerlaw"
    for (c, p), key in [((bb, "kT"), "bb_kT"), ((bb, "norm"), "bb_norm"),
                        ((pw, "PhoIndex"), "pow_gamma"), ((pw, "norm"), "pow_norm")]:
        par = m(ix[(c, p)])
        par.values = cont[key]["value"]
        par.frozen = True
    if FREE_NORM:
        ib, ip = ix[(bb, "norm")], ix[(pw, "norm")]
        m(ip).values = [cont["pow_norm"]["value"], 1e-5, 0.0, 0.0, 1.0, 1.0]
        m(ip).frozen = False
        m(ib).link = f"{cont['bb_norm']['value'] / cont['pow_norm']['value']:.8e} * {ip}"
    # Limits. zxipcf segfaults when a derivative step leaves its table (log xi = 6 edge, reached when the fit
    # tries to make the ionised layer transparent); keep log xi <= 5.0 (as SPEX xabs; transparent there anyway) and Nh >= 0.06 (table floor 0.05).
    # Cap neutral columns at 1e24 cm^-2 (Compton-thick; TBabs/TBpcf would otherwise run off to 1e27).
    if model in ("M1", "M2"):
        m(ix[("TBpcf", "nH")]).values = [1.0, 0.01, 0.0, 0.0, 100.0, 100.0]
    else:
        m(ix[("TBabs_2", "nH")]).values = [1.0, 0.01, 0.0, 0.0, 100.0, 100.0]
    if model == "M2":
        m(ix[("zxipcf", "Nh")]).values = [5.0, 0.05, 0.06, 0.06, 100.0, 100.0]
        m(ix[("zxipcf", "log_xi")]).values = [2.0, 0.03, -2.9, -2.9, 5.0, 5.0]
    return m, ix


def free_params(model, ix):
    loc = "TBabs_2" if model == "M0" else "TBpcf"
    f = {"loc_nh": ix[(loc, "nH")]}
    if model in ("M1", "M2"):
        f["loc_pcf"] = ix[("TBpcf", "pcf")]
    if model == "M2":
        f.update({"xabs_nh": ix[("zxipcf", "Nh")], "xabs_logxi": ix[("zxipcf", "log_xi")],
                  "xabs_cvr": ix[("zxipcf", "CvrFract")]})
    if FREE_NORM:
        f["pow_norm"] = ix[("powerlaw", "norm")]
    return f


def seeds(model, best_prev):
    nh = [0.3, 2.0, 6.0, 15.0]
    if model == "M0":
        return [{"loc_nh": v} for v in nh]
    if model == "M1":
        return [{"loc_nh": a, "loc_pcf": b} for a, b in itertools.product(nh, [0.5, 0.8, 0.95])]
    locs = [{"loc_nh": 6.0, "loc_pcf": 0.7}]
    if best_prev:
        locs.insert(0, {k: best_prev[k]["value"] for k in ("loc_nh", "loc_pcf")})
    return [dict(l, xabs_nh=a, xabs_logxi=b, xabs_cvr=c)
            for l, a, b, c in itertools.product(locs, [1.0, 5.0, 20.0], [0.5, 1.5, 2.5, 3.5], [0.5, 0.9])]


def _in_child(fn, *a):
    """Run fn(*a) in a forked child and return its result, or None if the child dies.

    XSPEC's zxipcf can segfault inside Fit.perform for some parameter combinations; a Python
    try/except cannot catch that, so every fit runs in a fork (which inherits the loaded data)."""
    r, w = os.pipe()
    pid = os.fork()
    if pid == 0:  # child
        os.close(r)
        try:
            out = json.dumps(fn(*a))
        except Exception as e:  # noqa: BLE001
            out = json.dumps({"error": str(e)})
        with os.fdopen(w, "w") as fh:
            fh.write(out)
        os._exit(0)
    os.close(w)
    with os.fdopen(r) as fh:
        data = fh.read()
    _, status = os.waitpid(pid, 0)
    if not data or os.WIFSIGNALED(status):
        return None
    res = json.loads(data)
    return None if "error" in res else res


def _fit_seed(model, cont, sd):
    m, ix = build(model, cont)
    fp = free_params(model, ix)
    for k, v in sd.items():
        m(fp[k]).values = v
    xspec.Fit.perform()
    xspec.Fit.perform()
    return {"stat": xspec.Fit.statistic, "vals": {k: m(i).values[0] for k, i in fp.items()}}


def _final(s, model, cont, vals):
    m, ix = build(model, cont)
    fp = free_params(model, ix)
    for k, v in vals.items():
        m(fp[k]).values = v
    xspec.Fit.perform()
    res = stat_summary(s, m)
    xspec.Fit.error("maximum 50 1.0 " + " ".join(str(i) for i in fp.values()))
    for k, i in fp.items():
        p = m(i)
        res[k] = {"value": p.values[0], "lo": p.error[0], "hi": p.error[1], "flag": p.error[2]}
    return res


def fit_model(s, model, cont, best_prev):
    best, n_crash = None, 0
    sds = seeds(model, best_prev)
    for sd in sds:
        r = _in_child(_fit_seed, model, cont, sd)
        if os.environ.get("XS_DEBUG"):
            print(f"    seed {sd} -> {None if r is None else round(r['stat'], 2)}", flush=True)
        if r is None:
            n_crash += 1
            continue
        if best is None or r["stat"] < best[0] - 1e-3:
            best = (r["stat"], sd, r["vals"])
    if best is None:
        raise RuntimeError(f"{model}: every seed crashed or failed")
    res = _in_child(_final, s, model, cont, best[2])
    if res is None:  # errors crashed: keep the best-fit values without errors
        res = {"stat": best[0], "dof": None, "C_expected": float("nan"), "C_expected_rms": float("nan"),
               "sigma": float("nan"), "errors_failed": True}
        for k, v in best[2].items():
            res[k] = {"value": v, "lo": float("nan"), "hi": float("nan"), "flag": "crash"}
    res.update({"best_seed": best[1], "n_seeds": len(sds), "n_seeds_crashed": n_crash})
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--obsid", default="0865600201")
    ap.add_argument("--intervals", default="Dipping,Dipping_LowFlux,Dipping_HighFlux,Shallow")
    ap.add_argument("--models", default="M0,M1,M2")
    ap.add_argument("--emin", type=float, default=0.7)
    ap.add_argument("--emax", type=float, default=8.0)
    ap.add_argument("--emin-lowflux", type=float, default=1.0, help="emin for Dipping_LowFlux (as in SPEX)")
    ap.add_argument("--free-norm", action="store_true",
                    help="free one overall continuum normalisation (bb/pow ratio fixed at Persistent)")
    ap.add_argument("--cont-json", help="freeze this continuum instead of refitting Persistent "
                    "(keys bb_kT, bb_norm, pow_gamma, pow_norm as {'value': x}); e.g. the SPEX fit converted")
    ap.add_argument("--tag", default="", help="suffix for the output directory absorber<tag>")
    args = ap.parse_args()
    global FREE_NORM
    FREE_NORM = args.free_norm
    pn = REPO / "products" / args.obsid / "pn"
    spec_dir, xs = pn / "spec", pn / "xspec"
    (xs / "Persistent").mkdir(parents=True, exist_ok=True)

    if args.cont_json:
        cont = json.loads(Path(args.cont_json).read_text())
        print(f"Continuum from {args.cont_json}: " + "  ".join(f"{k}={cont[k]['value']:.4g}" for k in
                                                              ("bb_kT", "bb_norm", "pow_gamma", "pow_norm")))
    else:
        cont = fit_persistent(spec_dir, xs / "Persistent", args.emin, args.emax)
    if not args.cont_json:
        print(f"Persistent continuum: W={cont['stat']:.1f} exp {cont['C_expected']:.1f}+-{cont['C_expected_rms']:.1f} "
          f"(dof {cont['dof']}) | " + "  ".join(f"{k}={cont[k]['value']:.4g}" for k in
                                                ("loc_nh", "bb_kT", "bb_norm", "pow_gamma", "pow_norm"))
          + f" | no-bb W={cont['stat_no_bb']:.1f}", flush=True)

    for interval in args.intervals.split(","):
        emin = args.emin_lowflux if interval == "Dipping_LowFlux" else args.emin
        tag = args.tag or ("_freenorm" if args.free_norm else "")
        out = xs / interval / f"absorber{tag}"
        out.mkdir(parents=True, exist_ok=True)
        summ = out / "summary.json"
        allres = json.loads(summ.read_text()) if summ.exists() else {}  # merge: keep models not rerun
        prev = allres.get("M1")
        for model in args.models.split(","):
            s = load(spec_dir, interval, emin, args.emax)
            r = fit_model(s, model, cont, prev)
            r.update({"interval": interval, "model": model, "emin": emin, "emax": args.emax})
            allres[model] = r
            if model == "M1":
                prev = r
            pars = "  ".join(f"{k}={v['value']:.4g}({v['lo'] - v['value']:+.2g}/{v['hi'] - v['value']:+.2g})"
                             for k, v in r.items() if isinstance(v, dict) and "value" in v)
            print(f"{interval:17s} {model}  W={r['stat']:.1f}  exp {r['C_expected']:.1f}+-{r['C_expected_rms']:.1f} "
                  f"({r['sigma']:+.1f} sig, dof {r['dof']})  | {pars}", flush=True)
            summ.write_text(json.dumps(allres, indent=1))  # after every model, so a crash keeps earlier ones


if __name__ == "__main__":
    main()
