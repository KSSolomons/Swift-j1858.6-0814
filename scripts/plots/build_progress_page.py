#!/usr/bin/env python
"""Build a single self-contained HTML progress page (Phases A-C) with every figure embedded.

Output: products/0865600201/phase_b/progress_report.html (also published as a private claude.ai artifact).
Re-run after regenerating figures (scripts/plots/make_phase_b_figures.py, make_phase_c_figures.py) or simulations.
"""
from __future__ import annotations

import base64
import html
import json
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
P = REPO / "products" / "0865600201"
OUT = P / "phase_b" / "progress_report.html"
SH = P / "rgs" / "spex" / "joint_Persistent_Shallow" / "fast" / "shape"


def pz(p):
    """p-value (and Gaussian-equivalent sigma when positive) for a table cell."""
    from statistics import NormalDist
    z = NormalDist().inv_cdf(1 - p) if p < 0.5 else None
    return f"{p:.3f} ({z:.1f}σ)" if z is not None and z > 0 else f"{p:.2f}"


def sgn(x, fmt="+.0f"):
    """Signed number with a typographic minus."""
    return format(x, fmt).replace("-", "−")


def phase_c_sections():
    """Phase C sections added 2026-11-24. Simulation-calibrated numbers are read from the JSON products, so a rebuild
    after more simulations updates them."""
    gs = json.loads((SH / "global_significance.json").read_text())
    tsig = json.loads((SH / "targeted" / "significance.json").read_text())
    tdat = json.loads((SH / "targeted" / "data.json").read_text())
    lim = {(r["line"], r["fwhm_kms"]): r for r in json.loads((SH / "line_upper_limits.json").read_text())}
    cmp19 = json.loads((SH / "comparison_2019.json").read_text())
    fek = json.loads((P / "pn" / "xspec" / "fek_freecont" / "inst_own" / "significance.json").read_text())
    cand = {(c["set"], c["width"], c["sign"]): c for c in gs["candidates"]}
    c3 = cand[("all positions", 3000, "em")]
    c3e = cand[("mask-edge positions excluded", 3000, "em")]
    c1 = cand[("all positions", 100, "em")]
    ca = max((c for c in gs["candidates"] if c["set"] == "all positions" and c["sign"] == "abs"), key=lambda c: c["dC"])
    s = []
    nsim, ntg = gs["n_sims"], tsig["n_sims"]

    s.append(f"""<section id="fek"><header><div class="eyebrow">Phase C · pn</div><h2>Fe K with pn: no Fe XXV or Fe XXVI absorption</h2>
<p>Persistent and Shallow, 0.7–10 keV, W-stat. Each interval has its own continuum, refitted with every trial line, and 10⁴ simulations calibrate the result. Extending to 10 keV exposed a background problem: the background columns at the CCD edge carry more instrumental Ni/Cu/Zn line emission than the source columns, so subtracting them faked "absorption lines" at 7.8–8.4 keV. Six nuisance Gaussians at the instrumental energies absorb this, and every result is repeated with two other backgrounds.</p></header>
<div class="tbl"><table><thead><tr><th>Test</th><th>Result</th></tr></thead><tbody>
<tr><td>Fe XXV + Fe XXVI absorption, one velocity (−5000…+1000 km/s)</td><td class="num">ΔW {fek["targeted"]["dW"]:.2f}, p = {fek["targeted"]["p"][0]:.2f}</td></tr>
<tr><td>Strongest emission, blind 5.5–7.3 keV</td><td class="num">ΔW {fek["blind"]["0.1_em"]["dW"]:.1f} at {fek["blind"]["0.1_em"]["E_keV"]:.2f} keV, p(whole) = {fek["blind"]["0.1_em"]["p_whole"][0]:.2f}</td></tr>
<tr><td>90% EW limits, absorption (worst case over backgrounds and velocities)</td><td class="num">Fe XXV &gt; −23 eV, Fe XXVI &gt; −26 eV</td></tr>
</tbody></table></div>
<p class="note">NICER (Asai et al. 2024) measured Fe XXVI absorption with EW 17 ± 5 eV over 2020 March 3–29, a range that includes this observation. Our pn value at rest is +1 eV (90%: −14…+16): a 1.1–2.0σ difference depending on the background, not a contradiction. NICER's month-long average may include dips; this test excludes them. Next: Fe K in the pn dip intervals.</p>
</section>""")

    s.append(f"""<section id="shape"><header><div class="eyebrow">Phase C · robustness</div><h2>RGS with the continuum shape free: nothing changes</h2>
<p>The blind scan had frozen the continuum shape at the pn Persistent fit. Now every fit, with or without a line and on data and simulations alike, also refits N<sub>H</sub>, bb temperature, Γ and the bb/pow ratio for each interval, within the uncertainties pn allows (a Gaussian prior from the pn likelihood), plus the level and instrument normalisations: 12 nuisance parameters in all. The model is linearised around the best fit with derivatives from SPEX, re-centred until converged, and checked against exact SPEX models.</p></header>
<div class="tbl"><table><thead><tr><th>Quantity</th><th>Shape frozen</th><th>Shape free</th></tr></thead><tbody>
<tr><td>C of the fit without a line</td><td class="num">1234.9</td><td class="num">1229.3 (+2.5 prior)</td></tr>
<tr><td>Change in scan ΔC (median, 5–95%)</td><td class="num">–</td><td class="num">+0.01 (−0.1…+0.25)</td></tr>
<tr><td>Broad emission 25.86 Å: ΔC</td><td class="num">15.3</td><td class="num">{c3["dC"]:.1f}</td></tr>
<tr><td>… p (same width, sign)</td><td class="num">0.007 (2.5σ)</td><td class="num">{pz(c3["p_same"][0])}</td></tr>
<tr><td>… p (whole search)</td><td class="num">0.053 (1.6σ)</td><td class="num">{pz(c3["p_whole"][0])}</td></tr>
<tr><td>… p (whole search), mask-edge positions excluded</td><td class="num">0.091 (1.3σ)</td><td class="num">{pz(c3e["p_whole"][0])}</td></tr>
<tr><td>Unresolved emission 25.88 Å, p (whole search)</td><td class="num">0.24</td><td class="num">{pz(c1["p_whole"][0])}</td></tr>
<tr><td>Best absorption ({ca["lambda_A"]:.2f} Å), p (whole search)</td><td class="num">0.50</td><td class="num">{pz(ca["p_whole"][0])}</td></tr>
<tr><td>N VII Lyα 90% EW range (unresolved)</td><td class="num">+5 … +318 mÅ</td><td class="num">{sgn(lim[("N VII Lya", 100)]["ew90_absorption_mA"])} … {sgn(lim[("N VII Lya", 100)]["ew90_emission_mA"])} mÅ</td></tr>
</tbody></table></div>
<p class="note">{nsim} noise-only simulations, in which the pn constraint is redrawn in every fake as well. The data do not ask for a different shape (ΔC ≈ 3 for 8 extra parameters), and every equivalent-width limit moves by ≲ 4 mÅ.</p>
</section>""")

    rows = sorted(tsig["windows"], key=lambda w: -w["dC"])[:4]
    best = {r["line"]: r for r in tdat["lines"]}
    tr = []
    for w in rows:
        line, sg = w["key"].split("|")
        b = best[line][sg]
        tr.append(f'<tr><td>{html.escape(line.replace("Lya", "Lyα"))} {"emission" if sg == "em" else "absorption"}</td><td class="num">{w["dC"]:.1f}</td>'
                  f'<td class="num">{sgn(b["v_kms"], "+d")}</td><td class="num">{pz(w["p_window"]["p"])}</td><td class="num">{pz(w["p_set"]["p"])}</td></tr>')
    jm = tsig["joint"]["joint|max"]
    s.append(f"""<section id="targeted"><header><div class="eyebrow">Phase C · targeted</div><h2>Target lines with a velocity shift: nothing significant</h2>
<p>Each target line is allowed a shift of up to ±3000 km/s (FWHM 100 and 1000 km/s, emission or absorption), with the continuum shape free. The 2019 lines (N VII, O VII triplet, O VIII) are also fitted together at one common velocity. {ntg} simulations calibrate both tests.</p></header>""")
    s.append(img("phase_b/figures/rgs_targeted_windows.png", "targeted velocity windows",
                 "Signed ΔC against velocity for each target line (emission up). Dashed lines: the value that noise alone exceeds in 1% of simulations for that line's window. Only Mg XII rises above it, at the edge of its window, which is where noise most often peaks. Last panel: the five 2019 lines fitted together at one velocity, far below its own 1% noise level."))
    s.append(f"""<div class="tbl"><table><thead><tr><th>Strongest window maxima</th><th>ΔC</th><th>v (km/s)</th><th>p (this window)</th><th>p (all target lines)</th></tr></thead><tbody>
{"".join(tr)}
<tr><td>2019 set at one velocity (5 lines)</td><td class="num">{jm["dC"]:.1f}</td><td class="num">–</td><td class="num">{pz(jm["p"])}</td><td class="num">–</td></tr>
</tbody></table></div>
<p class="note">"p (all target lines)" counts every line and both signs as one search, the fair comparison for whichever window happens to peak highest.</p>
</section>""")

    o7 = {r["line"]: r for r in cmp19 if r["fwhm_kms"] == 100 and r["v_kms"] != 0}
    s.append(f"""<section id="epochs"><header><div class="eyebrow">Phase C · comparison</div><h2>The 2019 emission lines are consistent with 2020</h2>
<p>Buisson et al. (2020) found N VII, O VII and O VIII emission in the 2019 RGS data. At the 2019 velocities, the 2020 spectrum gives the same photon fluxes within the errors. It is not sensitive enough to detect the lines on its own.</p></header>""")
    s.append(img("phase_b/figures/comparison_2019.png", "2019 vs 2020 line fluxes",
                 f"Line photon fluxes with 90% intervals: 2020 (this observation, continuum shape free) against 2019. z is the difference in units of the combined error. The only tension, at most {max(r['tension_z'] for r in o7.values()):.1f}σ before counting trials, arises if the 2019 O VII flux was all in the intercombination or resonance line, as the 2019 high-density result implies. In 2020 the forbidden line is the strongest O VII component."))
    s.append("</section>")
    return s


def git_head():
    try:
        return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=REPO, capture_output=True, text=True).stdout.strip()
    except OSError:
        return "?"


def img(rel, alt, caption):
    data = base64.b64encode((P / rel).read_bytes()).decode()
    return f"""<figure>
  <div class="plate"><img src="data:image/png;base64,{data}" alt="{html.escape(alt)}" loading="lazy"></div>
  <figcaption>{caption}<span class="path">products/0865600201/{html.escape(rel)}</span></figcaption>
</figure>"""


CSS = """
:root {
  /* Layout: one reading column (~72ch) with full-column figure plates; summary first, then the analysis in order. */
  --bg: #f6f7f9; --surface: #ffffff; --plate: #ffffff; --ink: #14171c; --ink-2: #4a5160; --ink-3: #737a88;
  --rule: #dfe2e8; --accent: #2a5bd7; --accent-soft: #e7edfb; --good: #1d7a4e; --warn: #a35b00;
  --f-head: "Space Grotesk", "Segoe UI", system-ui, sans-serif;
  --f-body: "Inter", "Segoe UI", system-ui, sans-serif;
  --f-mono: "JetBrains Mono", ui-monospace, "SFMono-Regular", Menlo, monospace;
}
@media (prefers-color-scheme: dark) { :root:not([data-theme="light"]) {
  --bg: #111318; --surface: #191c22; --plate: #f3f4f6; --ink: #e8eaee; --ink-2: #b4bac6; --ink-3: #8a91a0;
  --rule: #2b303a; --accent: #7fa2ff; --accent-soft: #1f2a44; --good: #5fcf98; --warn: #f0a640; color-scheme: dark } }
:root[data-theme="dark"] {
  --bg: #111318; --surface: #191c22; --plate: #f3f4f6; --ink: #e8eaee; --ink-2: #b4bac6; --ink-3: #8a91a0;
  --rule: #2b303a; --accent: #7fa2ff; --accent-soft: #1f2a44; --good: #5fcf98; --warn: #f0a640; color-scheme: dark }
body { background: var(--bg); color: var(--ink); font: 15px/1.6 var(--f-body); }
.wrap { max-width: 980px; margin: 0 auto; padding-block: 40px 80px;
  padding-left: max(16px, env(safe-area-inset-left, 0px)); padding-right: max(16px, env(safe-area-inset-right, 0px));
  display: grid; gap: 48px; }
header { display: grid; gap: 10px; }
.eyebrow { font: 600 12px/1.2 var(--f-mono); letter-spacing: .08em; text-transform: uppercase; color: var(--accent); }
h1 { font: 600 clamp(28px, 5vw, 40px)/1.1 var(--f-head); margin: 0; text-wrap: balance; }
h2 { font: 600 24px/1.2 var(--f-head); margin: 0; text-wrap: balance; }
h3 { font: 600 17px/1.3 var(--f-head); margin: 0; }
p { margin: 0; max-width: 72ch; color: var(--ink-2); }
.meta { font: 13px/1.5 var(--f-mono); color: var(--ink-3); }
section { display: grid; gap: 20px; }
section > header { gap: 6px; border-top: 1px solid var(--rule); padding-top: 20px; }
.findings { display: grid; gap: 12px; grid-template-columns: repeat(auto-fit, minmax(260px, 1fr)); }
.finding { background: var(--surface); border: 1px solid var(--rule); border-radius: 10px; padding: 16px 18px;
  display: grid; gap: 6px; align-content: start; }
.finding b { font: 600 15px/1.35 var(--f-head); color: var(--ink); }
.finding span { font-size: 14px; color: var(--ink-2); }
figure { margin: 0; display: grid; gap: 10px; }
.plate { background: var(--plate); border: 1px solid var(--rule); border-radius: 8px; padding: 10px; }
.plate img { display: block; width: 100%; height: auto; }
figcaption { font-size: 14px; color: var(--ink-2); max-width: 80ch; display: grid; gap: 4px; }
.path { font: 12px/1.4 var(--f-mono); color: var(--ink-3); overflow-wrap: anywhere; }
.tbl { overflow-x: auto; border: 1px solid var(--rule); border-radius: 8px; background: var(--surface); }
table { border-collapse: collapse; width: 100%; font-size: 14px; font-variant-numeric: tabular-nums; }
th, td { text-align: left; padding: 8px 12px; border-bottom: 1px solid var(--rule); white-space: nowrap; }
th { font: 600 12px/1.3 var(--f-mono); letter-spacing: .04em; text-transform: uppercase; color: var(--ink-3); }
tr:last-child td { border-bottom: 0; }
td.num { font-family: var(--f-mono); font-size: 13px; }
.ok { color: var(--good); font-weight: 600; }
.bad { color: var(--warn); font-weight: 600; }
.note { background: var(--accent-soft); border-radius: 8px; padding: 14px 16px; font-size: 14px; color: var(--ink); max-width: 80ch; }
ul { margin: 0; padding-left: 20px; color: var(--ink-2); max-width: 76ch; display: grid; gap: 6px; }
nav { display: flex; flex-wrap: wrap; gap: 8px 16px; font: 13px var(--f-mono); }
nav a { color: var(--accent); text-decoration: none; }
nav a:hover, nav a:focus-visible { text-decoration: underline; }
a:focus-visible { outline: 2px solid var(--accent); outline-offset: 2px; }
"""


def build():
    s = []
    s.append("""<title>Swift J1858 Progress</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link rel="preconnect" href="https://fonts.googleapis.com"><link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Inter:wght@400;600&family=JetBrains+Mono:wght@400;600&family=Space+Grotesk:wght@600&display=swap">
<style>""" + CSS + "</style>")
    s.append("""<div class="wrap">
<header>
  <div class="eyebrow">XMM-Newton ObsID 0865600201 · EPIC-pn timing + RGS</div>
  <h1>Swift J1858.6−0814: data checks, continuum, dips and line search</h1>
  <p>Where the line-search project stands: what the data look like, how the continuum and the dips were modelled, which problems were found and fixed on the way, and what the line searches show.</p>
  <div class="meta">Status 2026-11-24 · branch cleanup/workspace-tidy · latest commit """ + git_head() + """ · full numbers in docs/phase_a_results.md and docs/phase_b_results.md</div>
  <nav aria-label="Sections"><a href="#findings">Key findings</a><a href="#timeline">Light curve</a><a href="#phase-a">Data checks</a><a href="#continuum">Continuum</a><a href="#dips">Dips (pn)</a><a href="#rgs">Dips (RGS)</a><a href="#scan">Line search</a><a href="#fek">Fe K</a><a href="#shape">Robustness</a><a href="#targeted">Targeted</a><a href="#epochs">2019 vs 2020</a><a href="#statistic">Fit statistic</a><a href="#next">Next</a></nav>
</header>""")

    s.append("""<section id="findings"><header><h2>Key findings so far</h2></header>
<div class="findings">
  <div class="finding"><b>Dips are absorption, not the source changing</b><span>With the Persistent continuum frozen, patchy neutral absorption brings every dip interval to within 1–3σ of a good fit. Full-covering absorption fails by tens to hundreds of σ.</span></div>
  <div class="finding"><b>Absorption deepens smoothly into the dips</b><span>N<sub>H</sub> goes from 1.7 to ~9 ×10<sup>22</sup> cm<sup>−2</sup> and the covering fraction from 0.6 to 0.9, going from high-flux to low-flux dip slices.</span></div>
  <div class="finding"><b>The ionised absorber is not robust</b><span>It is needed only in the mixed Dipping average (log ξ ≈ 1.2–1.45). In the low-flux slice it is neutral; in the high-flux slice it is absent.</span></div>
  <div class="finding"><b>“Shallow” is the persistent state, 4% brighter</b><span>Same column as Persistent, no extra absorption, and twice Persistent's RGS counts. Combining the two triples the RGS data for the line search.</span></div>
  <div class="finding"><b>pn continuum carries over to RGS</b><span>Freezing the pn continuum (and the pn dip absorbers) fits all RGS intervals, with no broad soft-band trend (slope −0.03 ± 0.04 per 10 Å).</span></div>
  <div class="finding"><b>No significant narrow line yet</b><span>Neither the blind RGS scan, nor the target lines with velocity shifts, nor Fe XXV/XXVI in pn show anything beyond what noise produces. Freeing the continuum shape changes none of this.</span></div>
  <div class="finding"><b>Consistent with 2019 and with NICER</b><span>The 2019 N VII, O VII and O VIII emission fluxes fit the 2020 RGS spectrum; NICER's Fe XXVI absorption is 1–2σ above the pn value, which excludes dips.</span></div>
  <div class="finding"><b>SPEX C-stat was inflated for pn</b><span>The timing-mode background is scaled up 7.08×, and C-stat ignores its noise. W-stat agrees between SPEX and XSPEC. pn now uses W-stat.</span></div>
</div></section>""")

    s.append("""<section id="timeline"><header><div class="eyebrow">Phase A · A7</div><h2>Light curve and interval definitions</h2>
<p>One 83 ks observation covering just over one orbit. Dipping fills orbital phase ~0.55–0.93; the eclipse (~4.1 ks totality) is at phase 1.0. Persistent is the cleanest non-dipping stretch; Shallow is everything else outside dips and the eclipse.</p></header>
<p class="note">Persistent was kept separate because it is the most stable stretch: 1.6% rms variability in 50 s bins, against 3–8% in the Shallow pieces. Shallow mixes a slightly brighter, same-colour stretch just after the eclipse (8.67 c/s vs 8.26, identical hardness) with segments holding small dips (bins down to 5.5 c/s), near the end of the dips (phase ~0.95) and leading into the next dip window (phase ~0.45–0.58). The small dips are about 2% of Shallow's counts, too few to change the spectrum, so Shallow is kept whole. In Phase C it is fitted jointly with Persistent (own normalisation), and any line candidate must appear in both.</p>""")
    s.append(img("phase_a/a7/a7_lightcurve.png", "pn light curve with intervals, hardness ratio and burst search",
                 "pn 0.5–10 keV light curve in 50 s bins (top), hardness ratio (middle) and the burst search (bottom; nothing crosses the dashed threshold, so no bursts). Shaded: Persistent (green), Shallow (orange), Dipping (red), predicted eclipse (grey). Dips are strongly harder, as expected for absorption."))
    s.append(img("phase_a/a7/a7_eclipse_zoom_cycle12.png", "eclipse zoom", "Left: the eclipse, with the rate normalised to the level just after it (1 = normal, 0 = source hidden). The source disappears within tens of seconds at ingress and returns at egress; totality lasts 4062 s, and the measured mid-eclipse is 4 s from the ephemeris prediction (±17 s), which confirms the timing. Soft X-rays (red) go out slightly earlier and return later than hard ones. Right: counts across the CCD columns after the eclipse (black, source visible) and during totality (red, source hidden). During totality the source columns sit at the background level, so the background columns (2–4) represent the background under the source. ±50 s around ingress and egress are trimmed out of Shallow."))
    s.append("""<div class="tbl"><table><thead><tr><th>Interval</th><th>pn counts</th><th>pn rate (c/s)</th><th>RGS1+2 net counts, 7–28 Å</th></tr></thead><tbody>
<tr><td>Persistent</td><td class="num">128 658</td><td class="num">8.30</td><td class="num">4 550</td></tr>
<tr><td>Shallow</td><td class="num">281 837</td><td class="num">8.55</td><td class="num">9 280</td></tr>
<tr><td>Dipping (all)</td><td class="num">97 509</td><td class="num">3.44</td><td class="num">1 410</td></tr>
<tr><td>Dip, high flux</td><td class="num">48 719</td><td class="num">6.32</td><td class="num">1 290</td></tr>
<tr><td>Dip, low flux</td><td class="num">48 223</td><td class="num">2.36</td><td class="num">~100</td></tr>
<tr><td>Eclipse</td><td class="num">1 451</td><td class="num">0.39</td><td class="num">~20</td></tr>
</tbody></table></div></section>""")

    s.append("""<section id="phase-a"><header><div class="eyebrow">Phase A · A2, A3</div><h2>Data checks: backgrounds and RGS coverage</h2>
<p>The spectra were re-extracted with a time-matched background and consistent GTIs. These plots justify the background choices used in every fit below.</p></header>""")
    s.append(img("phase_a/a2/a2_background.png", "pn background check", "pn timing mode: the background columns (RAWX 3–8) compared with the eclipse (left), and the true background as a fraction of the source (right). It is a few percent of the source except below 1 keV and above 8 keV, and far larger in dips. Source leakage into RAWX 3–5 is under 1% below 3 keV."))
    s.append(img("phase_a/a3/a3_rgs_coverage.png", "RGS coverage and masks", "RGS channel masks: dead CCDs (RGS1 ~10.5–13.8 Å, RGS2 ~20–24 Å), gaps, hot-pixel spikes and ISM edges. Masked ranges are removed before binning in every RGS fit."))
    s.append(img("rgs/bkgmodel_test/rgs_model_vs_local_bkg.png", "RGS model vs local background", "Test of the rgsproc model background against the local background. The model background over-predicts by 10–20% above 20 Å, so the local background is used."))
    s.append(img("rgs/bkg_smooth_check.png", "RGS smoothed background", "The local RGS background smoothed per CCD segment (σ = 0.3 Å), with hot-pixel spikes masked. Residuals (bottom) stay within ±3σ with no structure, so smoothing removes noise without moving features."))
    s.append("</section>")

    s.append("""<section id="continuum"><header><div class="eyebrow">Phase B · B1, B3</div><h2>Persistent continuum</h2>
<p>Galactic N<sub>H</sub> fixed at the HI4PI value; local absorber × (blackbody + power law), 0.7–8 keV. The blackbody is required. SPEX and XSPEC agree on the shape.</p></header>""")
    s.append("""<div class="tbl"><table><thead><tr><th>pn Persistent</th><th>SPEX</th><th>XSPEC</th></tr></thead><tbody>
<tr><td>Fit statistic (expected)</td><td class="num">W 55.3 / C 68.6 (78 ± 12)</td><td class="num">W 71.6 (77 ± 12)</td></tr>
<tr><td>Local N<sub>H</sub> (10<sup>20</sup> cm<sup>−2</sup>)</td><td class="num">5.9 ± 1.6</td><td class="num">10.7 ± 2.4</td></tr>
<tr><td>Blackbody kT (keV)</td><td class="num">0.649</td><td class="num">0.643 (0.628–0.661)</td></tr>
<tr><td>Power-law Γ</td><td class="num">1.524</td><td class="num">1.551 (1.505–1.594)</td></tr>
<tr><td>Without the blackbody</td><td class="num">C 148.9</td><td class="num">W 228.2</td></tr>
</tbody></table></div>""")
    s.append(img("pn/spex/Persistent/check/b1_pn_persistent_resid.png", "pn Persistent residuals", "pn Persistent fit residuals (SPEX). No structure; an Fe K Gaussian improves C by only 3.7, so it is not required."))
    s.append(img("rgs/spex/Persistent/check/b1_rgs_persistent_resid.png", "RGS Persistent residuals", "RGS Persistent residuals. The extreme points are thin bins at mask edges with no source counts (to be dropped in Phase C). Two moderate deficits at 10.2 Å (RGS1) and 16.76 Å (RGS2) are on the watch list, not detections."))
    s.append(img("rgs/spex/pnfrozen_nhfree/resid/broadband_ratio.png", "RGS broad-band ratio", "RGS Persistent with the pn continuum frozen: data/model in 2 Å bands. No broad trend (slope −0.03 ± 0.04 per 10 Å). The RGS2 point at 25–27 Å (+3σ) lies past the O K edge where background dominates."))
    s.append("</section>")

    s.append("""<section id="dips"><header><div class="eyebrow">Phase B · B5 (pn)</div><h2>Dips: three absorption models of increasing complexity</h2>
<p>The continuum (shape and normalisation) is frozen to Persistent and only absorbers vary. Each model adds one ingredient to the previous one, and a step is kept only if it improves the fit by much more than its extra parameters could by chance. M0: one neutral absorber covering the whole source (is a dip just more gas?). M1: the gas covers only part of the source (does some light get through?). M2: M1 plus a second, ionised layer (is any gas ionised?). XSPEC fits use 4–48 starting points per model.</p></header>""")
    s.append(img("phase_b/figures/pn_unfolded_models.png", "unfolded best-fit models", "Best-fit models in E·F<sub>E</sub>: the same intrinsic source (dotted) seen through progressively thicker and patchier absorption. The narrow features in the Dipping curve come from the ionised layer, which is needed only for that mixed interval."))
    s.append(img("phase_b/figures/pn_spectra_intervals.png", "pn spectra by interval", "pn spectra of every interval with its best model, and the residuals (bottom). Persistent and Shallow overlap almost exactly; the dips lose the soft X-rays first."))
    s.append(img("phase_b/figures/pn_dipping_ladder.png", "Dipping: three absorption models", "The three models fitted to Dipping, with how far each misses the data (lower panels, in units of the error bars). Why partial covering and a second layer are needed. Full covering (M0) removes all soft flux and misses by up to 25σ. Partial covering (M1) leaves a soft floor but a ±5σ wave remains. M2 matches. Dashed: the unabsorbed Persistent spectrum."))
    s.append("""<div class="tbl"><table><thead><tr><th>Interval (XSPEC W)</th><th>M0</th><th>M1</th><th>M2</th><th>Expected</th><th>Absorber of the best model</th></tr></thead><tbody>
<tr><td>Dip, high flux</td><td class="num">520</td><td class="num ok">112 (+3.3σ)</td><td class="num">107</td><td class="num">72 ± 12</td><td>N<sub>H</sub> 1.7×10<sup>22</sup>, 61% covered</td></tr>
<tr><td>Dipping (all)</td><td class="num">3246</td><td class="num">390</td><td class="num ok">106 (+2.4σ)</td><td class="num">77 ± 12</td><td>N<sub>H</sub> 8.2×10<sup>22</sup> at 62% + ionised 2.0×10<sup>22</sup>, log ξ 1.25</td></tr>
<tr><td>Dip, low flux</td><td class="num">528</td><td class="num">209</td><td class="num ok">82 (+1.3σ)</td><td class="num">67 ± 12</td><td>N<sub>H</sub> 8.8×10<sup>22</sup> at 72% + 1.1×10<sup>22</sup> at 91%, log ξ &lt; −1.3 (neutral)</td></tr>
<tr><td>Shallow, norm free</td><td class="num ok">94 (+1.0σ)</td><td class="num">91</td><td class="num">87</td><td class="num">81 ± 13</td><td>Persistent column; source 3.9% brighter</td></tr>
</tbody></table></div>""")
    s.append(img("phase_b/figures/pn_residuals_best.png", "residuals of best models", "Residuals of each interval's best model, with W and its expected value. No narrow features stand out; the remaining excess in the dips is spread across the band, consistent with averaging over different dip depths."))
    s.append("</section>")

    s.append("""<section id="rgs"><header><div class="eyebrow">Phase B · B5 (RGS)</div><h2>RGS with the pn models frozen</h2>
<p>The pn continuum and the pn dip absorber are frozen; only the overall scale, RGS2/RGS1 and the local N<sub>H</sub> are free. All intervals are acceptable, and N<sub>H</sub> agrees with pn within 1.5σ except Shallow (2.7σ higher in RGS).</p></header>""")
    s.append(img("phase_b/figures/rgs_intervals.png", "RGS spectra with pn-derived models", "RGS1 (colour) and RGS2 (grey) with the pn-derived models, binned to 0.25 Å for display only. The breaks are the dead CCDs. Shallow has the most RGS counts and is the best place to look for narrow lines."))
    s.append("""<div class="tbl"><table><thead><tr><th>RGS interval</th><th>C</th><th>Expected</th><th>Local N<sub>H</sub> RGS</th><th>Local N<sub>H</sub> pn</th><th>Scale RGS (pn)</th></tr></thead><tbody>
<tr><td>Persistent</td><td class="num">586.6</td><td class="num">590 ± 35</td><td class="num">6.5×10<sup>20</sup></td><td class="num">5.9×10<sup>20</sup></td><td class="num">1.02</td></tr>
<tr><td>Shallow</td><td class="num">645.0</td><td class="num">611 ± 35</td><td class="num bad">8.8 ± 0.8×10<sup>20</sup></td><td class="num">6.6×10<sup>20</sup></td><td class="num">1.022 (1.038)</td></tr>
<tr><td>Dip, high flux</td><td class="num">564.6</td><td class="num">557 ± 32</td><td class="num">1.71×10<sup>22</sup></td><td class="num">1.64×10<sup>22</sup></td><td class="num">1.03 (1.00)</td></tr>
<tr><td>Dipping (all)</td><td class="num">495.3</td><td class="num">542 ± 34</td><td class="num">4.9×10<sup>22</sup></td><td class="num">6.5×10<sup>22</sup></td><td class="num">0.94 (1.00)</td></tr>
</tbody></table></div>""")
    s.append(img("phase_b/figures/rgs_joint_ratio.png", "joint RGS fit residuals", "Phase C baseline: Persistent and Shallow RGS fitted together with one shared model and a separate normalisation for each spectrum (C = 1234.9, expected 1202 ± 50). Data/model in 0.5 Å bins. Both are flat within ~10% up to 20 Å. Shallow is 2–6% fainter than Persistent in RGS although 3% brighter in pn: it has slightly more soft absorption from its small dips, which also explains the higher N<sub>H</sub> RGS found for Shallow alone. Sharing one N<sub>H</sub> costs ΔC = 3.3 (~1.8σ)."))
    s.append("""</section>""")

    s.append("""<section id="scan"><header><div class="eyebrow">Phase C · C2–C4</div><h2>Blind line search: nothing significant</h2>
<p>A Gaussian is stepped every 0.02 Å across 7–28 Å at three widths, fitting only its strength (emission or absorption) on top of the frozen joint baseline. 1020 noise-only simulations, scanned identically, calibrate how large a peak noise produces somewhere in the search.</p></header>""")
    s.append(img("phase_b/figures/rgs_line_scan.png", "RGS line scan", "Signed ΔC for each line width (emission up, absorption down). Grey dots: within 0.05 Å of a mask edge. Dashed: ΔC = 9 (local 3σ). With ~3000 trials, noise alone gives a largest peak of ΔC ≈ 10 in a typical search and 13.7 in 10% of searches. The strongest feature, broad emission at 25.9 Å (ΔC 15.3), has a whole-search probability of 0.053 (1.6σ). It sits past the O K edge where the background dominates, on a mask edge, with no identification. No absorption feature exceeds noise."))
    s.append("""<div class="tbl"><table><thead><tr><th>Strongest feature</th><th>ΔC</th><th>p (same width, sign)</th><th>p (whole search)</th></tr></thead><tbody>
<tr><td>Broad emission, 25.86 Å (3000 km/s)</td><td class="num">15.3</td><td class="num">0.007 (2.5σ)</td><td class="num">0.053 (1.6σ)</td></tr>
<tr><td>Same, mask-edge positions excluded</td><td class="num">13.5</td><td class="num">0.016 (2.2σ)</td><td class="num">0.091 (1.3σ)</td></tr>
<tr><td>Unresolved emission, 25.88 Å</td><td class="num">12.1</td><td class="num">0.091 (1.3σ)</td><td class="num">0.24 (0.7σ)</td></tr>
<tr><td>Best absorption, 13.74 Å</td><td class="num">10.2</td><td class="num">0.32 (0.5σ)</td><td class="num">0.50 (0σ)</td></tr>
</tbody></table></div>
<h3>Limits on the target lines</h3>
<p>Fitted at rest wavelength on the joint spectrum; 90% ranges of equivalent width (ΔC = 2.706), positive = emission. No line is required (all ΔC &lt; 6).</p>
<div class="tbl"><table><thead><tr><th>Line</th><th>λ (Å)</th><th>RGS</th><th>Best EW (mÅ)</th><th>90% range (mÅ)</th></tr></thead><tbody>
<tr><td>N VII Lyα</td><td class="num">24.78</td><td>2</td><td class="num">+143</td><td class="num">+5 … +318</td></tr>
<tr><td>O VII r / i / f</td><td class="num">21.60 / 21.80 / 22.10</td><td>1</td><td class="num">−65 / +61 / +154</td><td class="num">−164…+72 / −74…+246 / −8…+356</td></tr>
<tr><td>O VIII Lyα</td><td class="num">18.97</td><td>1+2</td><td class="num">+34</td><td class="num">−13 … +88</td></tr>
<tr><td>Fe XVII</td><td class="num">17.05</td><td>2</td><td class="num">−65</td><td class="num">−102 … −17</td></tr>
<tr><td>Fe XVII</td><td class="num">15.01</td><td>1+2</td><td class="num">−29</td><td class="num">−51 … −3</td></tr>
<tr><td>Ne IX r</td><td class="num">13.45</td><td>2</td><td class="num">−15</td><td class="num">−45 … +20</td></tr>
<tr><td>Ne X Lyα</td><td class="num">12.13</td><td>2</td><td class="num">0</td><td class="num">−28 … +33</td></tr>
<tr><td>Mg XI r</td><td class="num">9.17</td><td>1+2</td><td class="num">−9</td><td class="num">−28 … +11</td></tr>
<tr><td>Mg XII Lyα</td><td class="num">8.42</td><td>1+2</td><td class="num">+30</td><td class="num">+9 … +53</td></tr>
</tbody></table></div>
<p class="note">Targeted Fe XVII absorption test: the four strong Fe XVII lines tied by their oscillator strengths, one velocity (±1000 km/s searched). Best ΔC 3.8, global p = 0.10 (1.3σ). The apparent absorption at 17.05 Å is far too strong relative to 15.01 Å for any real Fe XVII absorber, and 16.78 Å is in emission in the joint spectrum, so the hints are unrelated noise. 90% limit on the 15.01 Å line in absorption: EW &gt; −48 mÅ (optically thin) or &gt; −20 mÅ (saturated).</p>
<p class="note">Checks behind these numbers: the fast simulation code reproduces the SPEX scan (ΔC to ~0.01), noise-only ΔC at a fixed wavelength follows χ²₁ exactly, the fake spectra match the data's goodness of fit, and injected lines are recovered at the expected strength. Along the way, SPEX's neutral absorber was found to produce negative flux at the O I 23.5 Å line core; this affects only a few RGS1 bins there.</p>
</section>""")

    s += phase_c_sections()

    s.append("""<section id="statistic"><header><div class="eyebrow">Phase B · method</div><h2>Fit statistic: why pn now uses W-stat</h2>
<p>SPEX C-stat was 25–100 higher than XSPEC for the same models. Swapping continua between the codes changed nothing; the cause is the statistic.</p></header>
<div class="tbl"><table><thead><tr><th>Fit</th><th>SPEX C-stat</th><th>SPEX W-stat</th><th>XSPEC W-stat</th></tr></thead><tbody>
<tr><td>Shallow M0, norm free</td><td class="num">126.9</td><td class="num ok">94.6</td><td class="num">94.2</td></tr>
<tr><td>Dipping M2</td><td class="num">150.2</td><td class="num ok">108.0</td><td class="num">106.3</td></tr>
<tr><td>High-flux dip M1</td><td class="num">138.5</td><td class="num ok">108.9</td><td class="num">111.7</td></tr>
</tbody></table></div>
<p class="note">The pn background region is 7.08× smaller than the source region, so the subtracted background carries ~50× its own Poisson variance. C-stat ignores it; W-stat includes it. The predicted inflation (18–45) matches what SPEX shows (13–70). Parameters do not change, but C-stat errors and line significances on pn were ~15–20% too optimistic. The SPEX workflow now defaults to W-stat for pn and C-stat for RGS, whose smoothed background is effectively noiseless.</p>
</section>""")

    s.append("""<section id="next"><header><h2>What is next</h2></header>
<ul>
<li>Fe K in the pn dip intervals, where an ionised absorber would show Fe XXVI most strongly (the NICER comparison).</li>
<li>The 2019 observations (0831791201, 0831791701), already reprocessed: run the same pipeline to recover the Buisson et al. lines as a check of the method, and compare the continuum states.</li>
<li>1σ errors for the B1 table; alternative continuum (disc blackbody + Comptonisation) for comparison.</li>
<li>Simulation refinement: resample the RGS background in the fakes (it is treated as known, which makes p-values slightly optimistic). N<sub>H</sub> and the continuum shape are now refitted in every fake.</li>
</ul></section>
</div>""")
    OUT.write_text("\n".join(s))
    print(f"wrote {OUT} ({OUT.stat().st_size / 1e6:.2f} MB)")


if __name__ == "__main__":
    build()
