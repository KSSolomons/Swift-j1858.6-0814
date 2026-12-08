#!/usr/bin/env python
"""Phase D figures: photoionised gas in 2019, absent in 2020 (run in the spex env; no SPEX/XSPEC calls).

  d1_lightcurves.png  : pn 0.5-10 keV light curves of the two 2019 observations and 2020 (same log scale).
  d2_sed.png          : unabsorbed SEDs (E F_E) that ionise the gas: 2019 pn-only M1-M3, pn + NuSTAR M2, 2020; the
                        13.6 eV - 13.6 keV band used for L_ion is shaded.
  d3_rgs_lines.png    : RGS (orders 1+2) data / continuum, 2019 with the best lines-only pion model and 2020 with
                        what the 2019 gas would give under the 2020 SED.
  d4_constraints.png  : Delta C (improvement over no gas) vs log xi, velocity, density and N_H, 2019 and 2020.
  d5_test_2020.png    : the 2020 test: Delta C vs amount of the 2019 gas in 2020 (lit by the 2020 SED).
  d6_geometry.png     : radius of the gas r = sqrt(L / n xi) vs density, for the observed and an intrinsic
                        (obscured) luminosity, against the binary separation and the neutron star's Roche lobe
                        (Knight et al. 2022, q = 0.14), and the density limit of Buisson et al. 2020.
Outputs to products/2019_joint/phase_d/figures/. 2019 results use the pn + NuSTAR SED (zoomed grid); the 2020
same-gas test uses pn-only luminosities in both years.
"""
from __future__ import annotations

import json
import sys
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from astropy.io import fits  # noqa: E402
from scipy.ndimage import median_filter  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "spex_cli"))
import fast_line_scan as F  # noqa: E402
import pion_emission_fit as P  # noqa: E402

PD19 = REPO / "products" / "2019_joint" / "phase_d"
PD20 = REPO / "products" / "0865600201" / "phase_d"
OUT = PD19 / "figures"
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
C19, C20, C3 = "#eb6834", "#2a78d6", "#00b894"   # 2019 orange, 2020 blue (reference slots 2, 1), third: aqua
L19, L20 = 5.880e36, 1.090e36                    # L(13.6 eV - 13.6 keV), erg/s: 2019 pn M2, 2020 persistent
L19_NU = 1.49e38                                 # 2019 pn + NuSTAR (strictly simultaneous) M2, unabsorbed
DIST_CM = 13.0 * 3.0857e21
LINES = [("N VII", 24.78), ("O VII", 21.80), ("O VIII", 18.97), ("Fe XVII", 17.05), ("Ne IX", 13.45),
         ("Ne X", 12.13)]


def style(ax):
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)


def label(ax, x, y):
    ax.set_xlabel(x, fontsize=8.5, color=INK2)
    ax.set_ylabel(y, fontsize=8.5, color=INK2)


def title(fig, text):
    width = int(fig.get_figwidth() * 12)                      # characters per line at 10.5 pt
    fig.suptitle("\n".join(textwrap.wrap(text, width)), x=0.02, ha="left", fontsize=10.5, color=INK)


# ---------------------------------------------------------------- d1 light curves
def lightcurve(evt, binsize=100.0):
    h = fits.open(evt)
    d = h["EVENTS"].data
    m = (d["RAWX"] >= 27) & (d["RAWX"] <= 47) & (d["PATTERN"] <= 4) & (d["PI"] >= 500) & (d["PI"] <= 10000)
    if "FLAG" in d.names:
        m &= d["FLAG"] == 0
    t, pi = d["TIME"][m], d["PI"][m]
    edges = np.arange(t.min(), t.max() + binsize, binsize)
    c = np.histogram(t, edges)[0].astype(float)
    soft = np.histogram(t[pi < 2000], edges)[0]
    hard = np.histogram(t[pi >= 2000], edges)[0]
    rate = np.where(c > 0, c / binsize, np.nan)
    hr = np.nansum(hard) / max(np.nansum(soft), 1)
    return (edges[:-1] - edges[0]) / 1e3, rate, h[0].header.get("DATE-OBS", "")[:10], hr


def fig_lightcurves():
    obs = [("0831791201", "products/0831791201/pn/pn_clean.evt"),
           ("0831791701", "products/0831791701/pn/pn_clean.evt"),
           ("0865600201", "products/0865600201/pn/no_barycorr_pn_clean.fits")]
    fig, axes = plt.subplots(3, 1, figsize=(10, 7.5), sharey=True)
    for ax, (o, f) in zip(axes, obs):
        style(ax)
        t, r, date, hr = lightcurve(REPO / f)
        col = C20 if o == "0865600201" else C19
        ax.plot(t, r, color=col, lw=0.9, drawstyle="steps-mid")
        ax.set_yscale("log")
        ax.text(0.01, 0.95, f"{date}  (XMM {o})   median {np.nanmedian(r):.1f} c/s,  hardness 2-10 / 0.5-2 keV = {hr:.2f}",
                transform=ax.transAxes, fontsize=9, color=INK, va="top")
        label(ax, "time since start (ks)", "pn count rate (c/s)")
    axes[0].set_ylim(0.1, 100)
    title(fig, "EPIC-pn light curves, 0.5-10 keV, 100 s bins (source columns, not background-subtracted). "
               "2019: faint, hard, flaring; 2020: brighter, softer, dips and an eclipse")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(OUT / "d1_lightcurves.png", dpi=180)
    plt.close(fig)


# ---------------------------------------------------------------- d2 SED
def sed_curve(c, e):
    kT, Kbb = c["bb_kT"]["value"], c["bb_norm"]["value"]
    G, Kpl = c["pow_gamma"]["value"], c["pow_norm"]["value"]
    bb = Kbb * 1.0344e-3 * e ** 2 / np.expm1(e / kT)
    pl = Kpl * e ** -G * np.exp(-0.1 / e) * np.exp(-e / 100.0)
    ef = (bb + pl) * e * 1.602e-9                              # erg cm^-2 s^-1 keV^-1 x keV = E F_E
    sel = (e >= 0.0136) & (e <= 13.6)
    de = np.gradient(e)
    lum = float(((bb + pl) * e * de)[sel].sum() * 1.602e-9 * 4 * np.pi * DIST_CM ** 2)
    return ef * e, lum                                         # E^2 N(E) ~ nu F_nu, erg cm^-2 s^-1


def fig_sed():
    e = np.logspace(-2, 2, 2000)
    fig, ax = plt.subplots(figsize=(8, 5))
    style(ax)
    ax.axvspan(0.0136, 13.6, color=GRID, alpha=0.5, lw=0)
    ax.text(0.016, 1.3e-12, "ionising band\n13.6 eV - 13.6 keV", fontsize=8, color=INK2)
    sd = REPO / "products" / "2019_joint" / "pn" / "xspec" / "sed"
    for name, ls in (("M2", "-"), ("M1", "--"), ("M3", ":")):
        c = json.loads((sd / f"{name}.json").read_text())
        y, lum = sed_curve(c, e)
        best = " (best pn-only)" if name == "M2" else ""
        ax.plot(e, y, color=C19, lw=1.8 if name == "M2" else 1.2, ls=ls,
                label=f"2019 pn {name}{best}: L_ion = {lum:.1e} erg/s")
    c = json.loads((REPO / "products" / "2019_joint" / "pn" / "xspec" / "sed_nustar_simult" / "M2.json").read_text())
    y, lum = sed_curve(c, e)
    ax.plot(e, y, color=C3, lw=2.0, label=f"2019 pn + NuSTAR M2 (adopted): L_ion = {lum:.1e} erg/s")
    c20 = json.loads((REPO / "products" / "0865600201" / "pn" / "xspec" / "Persistent" / "continuum.json").read_text())
    y, lum = sed_curve(c20, e)
    ax.plot(e, y, color=C20, lw=1.8, label=f"2020 persistent: L_ion = {lum:.1e} erg/s")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-12, 3e-7)
    ax.set_xlim(0.01, 100)
    label(ax, "energy (keV)", "E² N(E), unabsorbed (erg cm⁻² s⁻¹)")
    ax.legend(fontsize=8, frameon=False, loc="upper right")
    title(fig, "Unabsorbed SEDs that ionise the gas (black body + power law). 2019 from pn alone (orange: M1 one "
               "absorber, M2 two, M3 absorber + scattered) and from strictly simultaneous pn + NuSTAR (aqua, M2)")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(OUT / "d2_sed.png", dpi=180)
    plt.close(fig)


# ---------------------------------------------------------------- shared: pion templates folded into the RGS data
def lines_only(g):
    lam, flux = g["lam"], g["flux"]
    size = int(P.LINES_ONLY_A / np.median(np.diff(lam))) | 1
    return lam, flux - median_filter(flux, size=(1, 1, 1, size))


def bin_lam(S):
    out = []
    for p in S.parts:
        sel = p["binid"] >= 0
        w = np.bincount(p["binid"][sel], p["chan_lam"][sel], p["nbin"])
        n = np.bincount(p["binid"][sel], None, p["nbin"])
        out.append(w / np.maximum(n, 1))
    return np.concatenate(out)


def template(S, g, lam, flux, xil, nh, den, v):
    i, j, k = (int(np.argmin(np.abs(g["xil"] - xil))), list(g["nh_cm2"]).index(nh), list(g["den_cm3"]).index(den))
    return S.fold(lam * (1 + v / P.C_KMS), flux[i, j, k])


def best19(kind="nu"):
    """2019 lines-only fit and its grid. nu: pn + NuSTAR SED (zoomed grid if present, else the wide one), for the
    2019 results. pn: the pn-only SED on the coarse grid, whose N_H and n values also exist in the 2020 grid, for
    the same-gas test (the 2020 luminosity is pn-only too, so the 2020/2019 ratio is like for like)."""
    if kind == "nu":
        for tag in ("nuM2_zoom", "nuM2"):
            f = PD19 / f"fit_2019_o12_lines_{tag}.json"
            if f.exists():
                return json.loads(f.read_text()), PD19 / f"pion_2019_{tag}" / "pion_grid.npz"
    return json.loads((PD19 / "fit_2019_o12_lines.json").read_text()), PD19 / "pion_2019_pnM2" / "pion_grid.npz"


def fig_rgs():
    nu, gnu = best19("nu")
    pn, gpn = best19("pn")
    b, bp = nu["best"], pn["best"]
    fig, axes = plt.subplots(2, 1, figsize=(11, 7), sharex=True)
    edges = np.arange(7.0, 37.0001, 0.2)
    xi20 = bp["xil"] + np.log10(L20 / L19)
    for ax, (setup, gf, bb, xil, yr, col, txt) in zip(axes, [
            ("2019_o12", gnu, b, b["xil"], "2019", C19,
             f"2019 best fit (pn + NuSTAR SED): log ξ {b['xil']:.2f}, N_H {b['nh_cm2']:.0e} cm⁻², "
             f"n {b['den_cm3']:.0e} cm⁻³, v {b['v_kms']:+d} km/s, covering {b['omeg']:.1e};  ΔC = {b['dC']:.0f}"),
            ("2020_o12", PD20 / "pion_2020" / "pion_grid.npz", bp, xi20, "2020", C20,
             f"2020 with the same gas lit by the 5× fainter 2020 source (log ξ {xi20:.2f}): a prediction, "
             "not a fit. The lines would be too faint to see")]):
        style(ax)
        S = P.setup(setup)
        g = np.load(gf)
        lam, flux = lines_only(g)
        t = bb["omeg"] * template(S, g, lam, flux, xil, bb["nh_cm2"], bb["den_cm3"], bb["v_kms"])
        lb = bin_lam(S)
        idx = np.digitize(lb, edges) - 1
        ok = (idx >= 0) & (idx < len(edges) - 1)
        sn = np.bincount(idx[ok], S.n_bin[ok], len(edges) - 1)
        sm = np.bincount(idx[ok], S.mu_bin[ok], len(edges) - 1)
        st = np.bincount(idx[ok], t[ok], len(edges) - 1)
        good = sm > 20
        x = 0.5 * (edges[1:] + edges[:-1])
        ax.errorbar(x[good], (sn / sm)[good], yerr=(np.sqrt(np.maximum(sn, 1)) / sm)[good], fmt="o", ms=2.2,
                    color=INK2, ecolor=GRID, elinewidth=0.8, label=f"{yr} RGS data / continuum")
        ax.plot(x[good], ((sm + st) / sm)[good], color=col, lw=1.6, drawstyle="steps-mid",
                label="photoionised emission model (pion)")
        ax.axhline(1, color=INK2, lw=0.8)
        ax.set_ylim(0.6, 1.9)
        ax.text(0.01, 0.96, txt, transform=ax.transAxes, fontsize=8.5, color=INK, va="top")
        ax.legend(fontsize=8, frameon=False, loc="upper right", bbox_to_anchor=(1, 0.88))
        label(ax, "", "data / continuum")
        for nm, l0 in LINES:
            lo = l0 * (1 + b["v_kms"] / P.C_KMS)
            ax.axvline(lo, color=GRID, lw=0.8, zorder=0)
            if ax is axes[0]:
                ax.text(lo, 0.63, nm, fontsize=7.5, color=INK2, ha="center")
    axes[-1].set_xlabel("wavelength (Å)", fontsize=8.5, color=INK2)
    axes[-1].set_xlim(7, 28.5)
    title(fig, "RGS orders 1+2, both RGS and both observations of each year combined in 0.2 Å bins for display "
               f"(the fits use the full binning). Grey lines: line positions at {b['v_kms']:+d} km/s")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(OUT / "d3_rgs_lines.png", dpi=180)
    plt.close(fig)


# ---------------------------------------------------------------- d4 constraints
def fig_constraints():
    # 2019: union of the wide and zoomed pn + NuSTAR grids (best dC at each value); 2020: its own grid
    u = {}
    for f in ("fit_2019_o12_lines_nuM2.json", "fit_2019_o12_lines_nuM2_zoom.json"):
        if (PD19 / f).exists():
            d = json.loads((PD19 / f).read_text())
            for key in ("dC_vs_xil", "dC_vs_v", "dC_vs_den", "dC_vs_nh"):
                for k, v in d[key].items():
                    u.setdefault(key, {})[float(k)] = max(v, u.get(key, {}).get(float(k), -1e9))
    f20 = json.loads((PD20 / "pion_2020" / "fit_2020_o12_lines.json").read_text())
    f20 = {key: {float(k): v for k, v in f20[key].items()} for key in u}
    fig, axes = plt.subplots(1, 4, figsize=(12, 3.6), sharey=True)
    for ax, key, xl, logx in zip(axes, ("dC_vs_xil", "dC_vs_v", "dC_vs_den", "dC_vs_nh"),
                                 ("log ξ (erg cm s⁻¹)", "velocity (km/s, + = redshift)", "density n (cm⁻³)",
                                  "column N_H (cm⁻²)"), (False, False, True, True)):
        style(ax)
        for d, col, nm in ((u, C19, "2019"), (f20, C20, "2020")):
            xs = np.array(sorted(d[key]))
            ax.plot(xs, [d[key][x] for x in xs], color=col, lw=1.8, marker="o", ms=4, label=nm)
        if logx:
            ax.set_xscale("log")
        label(ax, xl, "ΔC, improvement over no gas" if ax is axes[0] else "")
    axes[0].legend(fontsize=8.5, frameon=False, loc="upper right")
    title(fig, "What the lines constrain (lines-only fit, pn + NuSTAR SED; each point: best ΔC with the other "
               "parameters free). 2019: log ξ ≈ 1.2, N_H ≈ 1e22 cm⁻², density 1e13-1e15 cm⁻³, v ≈ +400 km/s; "
               "2020: no detection")
    fig.tight_layout(rect=(0, 0, 1, 0.88))
    fig.savefig(OUT / "d4_constraints.png", dpi=180)
    plt.close(fig)


# ---------------------------------------------------------------- d5 the 2020 test
def fig_test2020():
    fit, _ = best19("pn")
    b = fit["best"]
    S = P.setup("2020_o12")
    g = np.load(PD20 / "pion_2020" / "pion_grid.npz")
    lam, flux = lines_only(g)
    c0 = F.cstat(S.n_bin, S.mu_bin)
    xi20 = b["xil"] + np.log10(L20 / L19)
    k = np.linspace(0, 80, 401)                    # covering in units of the 2019 covering
    fig, ax = plt.subplots(figsize=(8, 4.8))
    style(ax)
    x0 = round(xi20 * 4) / 4
    for xi, lw, ls in ((x0, 2.0, "-"), (x0 - 0.25, 1.1, "--"), (x0 + 0.25, 1.1, ":")):
        t = b["omeg"] * template(S, g, lam, flux, xi, b["nh_cm2"], b["den_cm3"], b["v_kms"])
        dc = np.array([c0 - F.cstat(S.n_bin, np.maximum(S.mu_bin + x * t, 1e-30)) for x in k])
        ax.plot(k, dc, color=C20, lw=lw, ls=ls, label=f"log ξ {xi:.2f}" + ("  (expected)" if lw > 1.5 else ""))
        if lw > 1.5:
            up = k[np.argmax((dc.max() - dc > 9) & (k > k[np.argmax(dc)]))]
            ax.axvspan(up, k[-1], color=GRID, alpha=0.6, lw=0)
            ax.text(up + 1, 0.06, f"excluded at ~3σ\n(≥ {up:.0f}× the 2019 amount)", fontsize=8, color=INK2,
                    va="bottom", transform=ax.get_xaxis_transform())
    ax.axvline(1, color=C19, lw=1.8, ls="--")
    ax.text(2, 0.06, "same gas as 2019 (1×):\nΔC ≈ 0, invisible in 2020", fontsize=8, color=INK, va="bottom",
            transform=ax.get_xaxis_transform())
    ax.axhline(0, color=INK2, lw=0.8)
    label(ax, "amount of gas in 2020, relative to 2019 (covering ÷ 2019 covering)", "ΔC vs no gas (up = better)")
    ax.legend(fontsize=8, frameon=False, loc="upper right")
    title(fig, "Would we have seen the 2019 gas in 2020? Same gas (n, N_H, r, velocity), ionised by the 5× fainter "
               "2020 source (pn-only luminosities both years). No: its lines would be far too faint, so 2020 says "
               "nothing about whether the gas left")
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    fig.savefig(OUT / "d5_test_2020.png", dpi=180)
    plt.close(fig)


# ---------------------------------------------------------------- d6 geometry
def binary():
    """Separation and neutron-star Roche lobe from Knight et al. 2022 (q = M2/M_NS = 0.14, P = 76841 s) for
    M_NS = 1.4-2.0 Msun; Roche lobe from Eggleton (1983) with q' = M_NS/M2."""
    P, q = 76841.3, 0.14
    out = []
    for mns in (1.4, 2.0):
        m = mns * (1 + q) * 1.989e33
        a = (6.674e-8 * m * P ** 2 / (4 * np.pi ** 2)) ** (1 / 3)
        qq = 1 / q
        rl = 0.49 * qq ** (2 / 3) / (0.6 * qq ** (2 / 3) + np.log(1 + qq ** (1 / 3)))
        out.append((a, rl * a))
    return (out[0][0], out[1][0]), (out[0][1], out[1][1])


def fig_geometry():
    fit, _ = best19("nu")
    b = fit["best"]
    # density and xi profiles: union of the wide and zoomed NuSTAR-SED grids (best dC at each value)
    prof_n, prof_x = {}, {}
    for f in ("fit_2019_o12_lines_nuM2.json", "fit_2019_o12_lines_nuM2_zoom.json"):
        if (PD19 / f).exists():
            d = json.loads((PD19 / f).read_text())
            for src, dst in ((d["dC_vs_den"], prof_n), (d["dC_vs_xil"], prof_x)):
                for k, v in src.items():
                    dst[float(k)] = max(v, dst.get(float(k), -1e9))
    top = max(prof_n.values())
    n90 = sorted(x for x, v in prof_n.items() if v >= top - 2.71)                    # ~90%, one parameter
    xis = sorted(x for x, v in prof_x.items() if v >= max(prof_x.values()) - 2.71)
    n = np.logspace(10, 17, 300)
    fig, ax = plt.subplots(figsize=(8, 5.2))
    style(ax)
    (a_lo, a_hi), (rl_lo, rl_hi) = binary()
    ax.axhspan(a_lo, a_hi, color=INK2, alpha=0.18, lw=0)
    ax.text(1.3e10, a_hi * 1.08, f"binary separation ({a_lo / 1e11:.1f}-{a_hi / 1e11:.1f} × 10¹¹ cm)", fontsize=8,
            color=INK)
    ax.axhspan(rl_lo, rl_hi, color=INK2, alpha=0.09, lw=0)
    ax.text(1.3e10, rl_lo * 0.75, "neutron star Roche lobe (q = 0.14, Knight+22)", fontsize=8, color=INK2)
    ax.axvspan(n90[0], n90[-1], facecolor=C3, alpha=0.10, lw=0)
    ax.text(n90[0] * 1.15, 1.4e8, f"density allowed by the lines\n({n90[0]:.0e}-{n90[-1]:.0e} cm⁻³, ~90%)",
            fontsize=8, color=INK)
    ax.axvspan(1e10, 1.5e11, facecolor=INK2, alpha=0.08, lw=0)
    ax.text(1.15e10, 1.4e8, "Buisson+20:\nn > 1.5e11", fontsize=8, color=INK2)
    for L, col, ls, a, nm in ((L19_NU, C3, "-", 0.25, f"pn + NuSTAR SED, L_ion {L19_NU:.1e} (adopted)"),
                              (L19, C19, "--", 0.15, f"pn-only SED, L_ion {L19:.1e}")):
        lo = np.sqrt(L / (n * 10 ** xis[-1]))
        hi = np.sqrt(L / (n * 10 ** xis[0]))
        ax.fill_between(n, lo, hi, color=col, alpha=a, lw=0)
        ax.plot(n, np.sqrt(L / (n * 10 ** b["xil"])), color=col, lw=1.8, ls=ls, label=nm)
        rb = np.sqrt(L / (b["den_cm3"] * 10 ** b["xil"]))
        ax.plot([b["den_cm3"]], [rb], "o", color=col, ms=7, mec="white", mew=1.5)
        r1, r2 = (np.sqrt(L / (x * 10 ** b["xil"])) for x in (n90[-1], n90[0]))
        ax.annotate(f"r ≈ {r1:.0e}-{r2:.0e} cm", (b["den_cm3"], rb), xytext=(10, 5), textcoords="offset points",
                    fontsize=8.5, color=INK)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e8, 3e13)
    ax.set_xlim(1e10, 1e17)
    label(ax, "gas density n (cm⁻³)", "distance from the neutron star r (cm)")
    ax.legend(fontsize=8, frameon=False, loc="upper right")
    title(fig, f"Where is the gas? r = √(L / n ξ); bands: log ξ {xis[0]:.1f}-{xis[-1]:.1f} (~90%); dots: best fit "
               f"(n = {b['den_cm3']:.0e} cm⁻³). With the adopted luminosity the gas sits at about the binary "
               "separation. Assumes no strong UV field (which would mimic high density)")
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    fig.savefig(OUT / "d6_geometry.png", dpi=180)
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for f in (fig_lightcurves, fig_sed, fig_rgs, fig_constraints, fig_test2020, fig_geometry):
        f()
        print("done", f.__name__, flush=True)


if __name__ == "__main__":
    main()
