#!/usr/bin/env python
"""Phase D: the 2019 broadband continuum (SED) for the pion photoionisation grids, from EPIC-pn (+ NuSTAR).

Data: the Full pn spectra of 0831791201 and 0831791701 (scripts/08_extract_2019_pn.sh), 0.7-10 keV, and with
--nustar the simultaneous NuSTAR FPMA/FPMB spectra 90501309002 / 90501309004 (scripts/09_nustar_2019.sh), 3-79 keV.
W-stat with background spectra, `opt` grouping, abundances lpgp, Galactic N_H 1.83e21 fixed (as for 2020).

Why NuSTAR: pn alone cannot fix the ionising luminosity. ~90% of the source sits behind ~1e24 cm^-2, and two
equally good pn models (W ~ 875-879 / 168) differ by ~30x in L_ion (1.7e36 vs 5.5e37 erg/s, 2026-12-07).

Models (shape and absorber shared by both observations; constant 1 = observation factor, 1 for obs 1 and free
for obs 2; constant 2 = instrument factor, 1 for pn and free for FPMA / FPMB, shared by the two observations):
  M1  pcf            TBabs(gal) * TBpcf * (bbodyrad + powerlaw)
  M2  2 x pcf        TBabs(gal) * TBpcf * TBpcf * (bbodyrad + powerlaw)
  M3  pcf + scatter  TBabs(gal) * (TBpcf * (bbodyrad + powerlaw) + powerlaw)   (scattered, unabsorbed fraction;
                     its index is tied to the main power law: scattering keeps the shape)
Power-law indices are confined to 1-3.5 in every model. Unconstrained, pn-only M3 ran to an unphysical corner
(pcf 1, N_H 2.8e24, a 0.22 keV black body of norm 4e9 and Gamma 6.2 standing in for a soft excess, L ~ 1e45).
L_ion: unabsorbed bbodyrad + powerlaw(s) between 13.6 eV and 13.6 keV, at 13 kpc, power law x exp(-0.1/E) x
exp(-E/100) (as pion_emission_grid.sed_from_xspec), exposure-weighted mean of the two observations (the RGS
lines average both). Caveat: 2019 flares ~100x in minutes, so this is a time-averaged SED, and NuSTAR and pn do
not cover exactly the same seconds (occultations): the instrument factors absorb the mean-flux difference only.
--simult: use only the intervals when XMM and NuSTAR both observed (scripts/10_simultaneous_2019.sh). Needed:
the full NuSTAR observations catch flares XMM missed (0831791201 / 90501309002: NuSTAR rate in the shared time
0.70x its full mean), which gave a NuSTAR/pn factor of ~1.7 in the full-observation joint fit (2026-12-08).
Output: products/2019_joint/pn/xspec/sed[_nustar][_simult]/{M1,M2,M3}.json and summary.json.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import xspec

REPO = Path(__file__).resolve().parents[2]
OBS = ("0831791201", "0831791701")
NUOBS = ("90501309002", "90501309004")
NUSTAR = "--nustar" in sys.argv
SIMULT = "--simult" in sys.argv                    # strictly simultaneous pn + NuSTAR (10_simultaneous_2019.sh)
SPEC = "spec_simult" if SIMULT else "spec"
OUT = REPO / "products" / "2019_joint" / "pn" / "xspec" / ("sed" + ("_nustar" if NUSTAR else "") + ("_simult" if SIMULT else ""))
GAL_NH = 0.183
PN_BAND = (0.7, 10.0)
NU_BAND = (3.0, 79.0)
DIST_CM = 13.0 * 3.0857e21
MODELS = {"M1": "TBpcf*(bbodyrad+powerlaw)",
          "M2": "TBpcf*TBpcf*(bbodyrad+powerlaw)",
          "M3": "(TBpcf*(bbodyrad+powerlaw)+powerlaw)"}
xspec.Xset.chatter = 0
xspec.Xset.logChatter = 0
xspec.Xset.abund = "lpgp"
xspec.Fit.query = "yes"
xspec.Fit.statMethod = "cstat"            # with background spectra loaded: W-stat
xspec.Fit.nIterations = 1000


def load():
    """Groups: pn obs1, pn obs2 [, FPMA obs1, FPMB obs1, FPMA obs2, FPMB obs2]. Returns [(obs index, inst)]."""
    xspec.AllData.clear()
    files, groups = [], []
    for k, o in enumerate(OBS):
        d = REPO / "products" / o / "pn" / SPEC
        files.append((d / "pn_source_spectrum_grp.pha", d / "pn_rmf.rmf", d / "pn_arf.arf", d / "pn_bkg_spectrum.fits",
                      PN_BAND))
        groups.append((k, "pn"))
    if NUSTAR:
        for k, o in enumerate(NUOBS):
            d = REPO / "products" / o / "nustar" / SPEC
            for m in "AB":
                s = f"nu{o}{m}01"
                files.append((d / f"{s}_sr_grp.pha", d / f"{s}_sr.rmf", d / f"{s}_sr.arf", d / f"{s}_bk.pha", NU_BAND))
                groups.append((k, "FPM" + m))
    for i, (pha, rmf, arf, bkg, band) in enumerate(files, start=1):
        os.chdir(pha.parent)
        xspec.AllData(f"{i}:{i} {pha}")
        s = xspec.AllData(i)
        s.response = str(rmf)
        s.response.arf = str(arf)
        s.background = str(bkg)
        s.ignore(f"**-{band[0]} {band[1]}-**")
    xspec.AllData.ignore("bad")
    return groups, [xspec.AllData(i).exposure for i in range(1, len(files) + 1)]


def ion_lum(m):
    """Unabsorbed L(13.6 eV - 13.6 keV), erg/s, from the model's bbodyrad and powerlaw components (group 1 norms)."""
    e = np.logspace(np.log10(0.0136), np.log10(13.6), 4001)
    ec, de = 0.5 * (e[1:] + e[:-1]), np.diff(e)
    f = np.zeros_like(ec)                                    # ph cm^-2 s^-1 per bin
    for cn in m.componentNames:
        c = getattr(m, cn)
        if cn.startswith("bbodyrad"):
            kT, K = c.kT.values[0], c.norm.values[0]
            f += K * 1.0344e-3 * ec ** 2 / np.expm1(ec / kT) * de
        elif cn.startswith("powerlaw"):
            G, K = c.PhoIndex.values[0], c.norm.values[0]
            f += K * ec ** -G * np.exp(-0.1 / ec) * np.exp(-ec / 100.0) * de
    return float((f * ec * 1.602e-9).sum() * 4 * np.pi * DIST_CM ** 2)


def fit(name, groups):
    xspec.AllModels.clear()
    m = xspec.Model("constant*constant*TBabs*" + MODELS[name])
    m(1).values, m(1).frozen = 1.0, True
    m(2).values, m(2).frozen = 1.0, True
    m(3).values, m(3).frozen = GAL_NH, True
    ng = len(groups)
    ms = [xspec.AllModels(g) for g in range(1, ng + 1)]
    obs2 = [g for g, (k, _) in enumerate(groups) if k == 1]
    for g in obs2:                                           # observation factor, one free value for obs 2
        ms[g](1).untie()
        ms[g](1).frozen = False
        if g != obs2[0]:
            ms[g](1).link = f"{m.nParameters * obs2[0] + 1}"
    for inst in ("FPMA", "FPMB"):                            # instrument factor, one per FPM, shared by both obs
        gi = [g for g, (_, i) in enumerate(groups) if i == inst]
        for j, g in enumerate(gi):
            ms[g](2).untie()
            ms[g](2).frozen = False
            if j:
                ms[g](2).link = f"{m.nParameters * gi[0] + 2}"
    pars = [m(i) for i in range(1, m.nParameters + 1)]
    nh = [p for p in pars if p.name == "nH"][1:]            # the TBpcf columns (the first nH is Galactic)
    cf = [p for p in pars if p.name == "CvrFract"]
    for p in pars:
        if p.name == "Redshift":
            p.frozen = True
    pl = [getattr(m, cn) for cn in m.componentNames if cn.startswith("powerlaw")]
    for c in pl[1:]:                                         # M3: scattered index = main index
        c.PhoIndex.link = f"{pl[0].PhoIndex.index}"
    best = None
    starts = [(5, 0.8), (50, 0.9), (150, 0.93), (500, 0.95), (2000, 0.95), (20, 0.6)]
    for s in starts:
        for j, p in enumerate(nh):
            p.values = [min(s[0] * (1 + 9 * j), 9000.0), 0.01, 0.0, 0.0, 1e4, 1e4]
        for p in cf:
            p.values = [s[1], 0.01, 0.0, 0.0, 1.0, 1.0]
        for cn in m.componentNames:
            c = getattr(m, cn)
            if cn.startswith("bbodyrad"):
                c.kT.values, c.norm.values = 1.5, 1.0
            elif cn.startswith("powerlaw"):
                if c.PhoIndex.link == "":
                    c.PhoIndex.values = [2.0, 0.01, 1.0, 1.0, 3.5, 3.5]
                c.norm.values = 0.01 if c is pl[0] else 1e-3
        try:
            xspec.Fit.perform()
        except Exception as exc:                              # noqa: BLE001
            print(f"  {name} start {s} failed: {exc}")
            continue
        if best is None or xspec.Fit.statistic < best[0] - 1e-3:
            best = (xspec.Fit.statistic, [[mm(i).values[0] for i in range(1, m.nParameters + 1)] for mm in ms])
    for mm, vals in zip(ms, best[1]):
        for i, v in enumerate(vals, start=1):
            if not mm(i).frozen and mm(i).link == "":
                mm(i).values = v
    xspec.Fit.perform()
    out = {"model": name, "expr": m.expression, "stat": xspec.Fit.statistic, "dof": xspec.Fit.dof,
           "nustar": NUSTAR, "groups": groups,
           "params": {f"{i}:{m(i).name}": m(i).values[0] for i in range(1, m.nParameters + 1) if not m(i).frozen},
           "obs2_factor": ms[obs2[0]](1).values[0]}
    for inst in ("FPMA", "FPMB"):
        gi = [g for g, (_, i) in enumerate(groups) if i == inst]
        if gi:
            out[f"{inst}_factor"] = ms[gi[0]](2).values[0]
    out["L_ion_obs1"] = ion_lum(m)
    return out, m


def to_continuum(r, m, w):
    """continuum.json-style dict for pion_emission_grid.sed-xspec (unabsorbed bbodyrad + main power law, mean of
    the two observations). M3's scattered power law has the same shape as the main one in practice; its norm is
    added to the main norm when the indices agree within 0.1, else the SED is flagged."""
    comps = {cn: getattr(m, cn) for cn in m.componentNames}
    bb = [c for n, c in comps.items() if n.startswith("bbodyrad")][0]
    pls = [c for n, c in comps.items() if n.startswith("powerlaw")]
    g0 = pls[0].PhoIndex.values[0]
    norm = sum(p.norm.values[0] for p in pls)
    flag = len(pls) > 1 and abs(pls[1].PhoIndex.values[0] - g0) > 0.1
    v = lambda x: {"value": x}                            # noqa: E731
    return {"bb_kT": v(bb.kT.values[0]), "bb_norm": v(bb.norm.values[0] * w), "pow_gamma": v(g0),
            "pow_norm": v(norm * w), "second_powerlaw_index_differs": bool(flag), "model": r["model"],
            "stat": r["stat"], "dof": r["dof"], "nustar": NUSTAR}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    groups, expo = load()
    e_pn = [expo[g] for g, (_, i) in enumerate(groups) if i == "pn"]
    res = {}
    for name in MODELS:
        r, m = fit(name, groups)
        w = (e_pn[0] + e_pn[1] * r["obs2_factor"]) / (e_pn[0] + e_pn[1])   # exposure-weighted mean scale
        r["mean_scale"] = w
        r["L_ion_mean"] = r["L_ion_obs1"] * w
        res[name] = r
        (OUT / f"{name}.json").write_text(json.dumps(to_continuum(r, m, w), indent=1))
        extra = "  ".join(f"{k} {r[k]:.3f}" for k in ("FPMA_factor", "FPMB_factor") if k in r)
        print(f"{name}: W {r['stat']:.1f} / {r['dof']}  L_ion(mean) {r['L_ion_mean']:.2e} erg/s  obs2 {r['obs2_factor']:.3f}"
              f"  {extra}\n    " + ", ".join(f"{k}={v:.4g}" for k, v in r["params"].items()), flush=True)
    (OUT / "summary.json").write_text(json.dumps(res, indent=1, default=str))


if __name__ == "__main__":
    sys.exit(main())
