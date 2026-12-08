# Phase B results: continuum fits, Swift J1858.6-0814, XMM 0865600201

*Started 2026-11-23. Companion to `docs/line_search_plan.md` §3. Spectra: re-extracted set (phase_a_results).*

## B1: pn Persistent (SPEX), first result

Setup (`scripts/spex_cli/run_workflow.py --instrument pn --interval Persistent --pn-energy-min 0.7 --pn-energy-max 8.0 --binning optimal --no-fit-iter-cap --best-fit-params products/0865600201/phase_b/start_pn_bbpow.json --run`):
- Model `hot(Galactic) × hot(local) × (bb + pow)`; both `hot` at T = 10⁻⁶ keV (neutral), SPEX default abundances (`abun reset`), distance 13 kpc.
- Galactic N_H frozen at the **HI4PI** value 1.83×10²¹ cm⁻² (HEASARC nH tool, 0.1° around the source). This is now the `galactic_nh` default in `workflow.py`; it was a hard-coded, unsourced 2×10²¹.
- 0.7–8 keV, `obin`, C-stat, local pn background (RAWX 2–4, time-matched).
- Start values matter: from the workflow defaults (pow norm 10⁻³) the fit ran away (Γ = −10, pow norm 0, C = 15 166). From realistic, all-free starting values (`phase_b/start_pn_bbpow.json`) it converges.

**Result: C = 68.6 vs expected 78.0 ± 12.5 (73 d.o.f.) → passes the B3 C-stat criterion.**

| Parameter | Value (90% errors, SPEX default) |
|---|---|
| N_H local (`hot` 2) | (5.9 ± 1.6)×10²⁰ cm⁻² (total with Galactic ≈ 2.4×10²¹) |
| bb kT | 0.649 (+0.014/−0.013) keV |
| bb norm | 8.3×10⁻⁹ (×10¹⁶ m²) |
| pow Γ | 1.524 (+0.034/−0.036) |
| pow norm | 0.987 ± 0.062 (×10⁴⁴ ph/s/keV at 1 keV) |

Checks (`products/0865600201/pn/spex/Persistent/check/`, plot `b1_pn_persistent_resid.png`):
- Residuals: χ² = 56 for 78 bins, runs test z = −1.6, no broad structure. Band means within ±0.4σ (largest: +0.35σ at 6–7.2 keV). The 1.8–2.4 keV calibration region shows nothing.
- **Blackbody required:** removing it gives C = 148.9 (ΔC = 80 for 2 parameters). The bb-norm 90% error reaching 0 is an artefact of SPEX's error search, not a real degeneracy.
- **Fe K Gaussian (Caruso: FWHM fixed 0.23 keV):** C = 64.9 (ΔC = 3.7 for 2 parameters), E = 6.55 ± 0.17 keV, norm (1.6 ± 0.8)×10⁻³ (1σ). **Not required in Persistent**; re-test in the dip intervals. Note: in SPEX `gaus`, `w` is the line *wavelength*; the width is `fwhm` (keV, free by default). The blind-search code sets `fwhm` correctly.

The old SPEX pn fits (e.g. Full, C = 7 823 vs 709) failed because of the broken spectra and/or the default starting values; with the corrected spectra the simple Caruso-type continuum fits.

## B1: RGS Persistent (SPEX)

Setup (`run_workflow.py --instrument rgs --interval Persistent --rgs-lam-min 7 --rgs-lam-max 28 --binning optimal --no-fit-iter-cap --best-fit-params products/0865600201/phase_b/start_from_pn_persistent.json --run`):
- RGS1 and RGS2, order 1, multi-sector (RGS1/RGS2 shape and norms tied; one free RGS2/RGS1 cross-normalisation).
- **Smoothed local background** (`port_to_spex.py rgs --rgs-bkg smooth`, the new default). The SPEX net counts match a direct calculation (2 204/2 205 and 2 791/2 791).
- **A3 masks applied** (`scripts/rgs_mask_to_spex.py` → `rgs/spex/rgs_mask_ignore_o1.com`; 41 + 28 ranges, ~13 Å per RGS). The workflow now executes this file before `obin` by default (`--no-rgs-mask` to disable).
- SPEX must run single-threaded for RGS (it segfaults in `conresp_mat` with OpenMP threads); `run_workflow.py` already forces this.

| Fit | C | Expected | Notes |
|---|---|---|---|
| All free | **573.0** | 588.6 ± 35.0 | passes. N_H(local) → 0, Γ = 2.61, bb kT = 0.62 keV, bb norm 3.0×10⁻⁸, pow norm 0.29; RGS2/RGS1 = 1.009 |
| pn Persistent shape frozen (N_H, kT, Γ), norms free | **584.0** | 590.7 ± 34.8 | ΔC = 11 for 3 fewer parameters (p ≈ 0.01, ~2.5σ). bb norm 1.12×10⁻⁸ (+35% vs pn), pow norm 0.924 (−6%); RGS2/RGS1 = 0.988 |

**Reading:**
- RGS alone (0.44–1.8 keV) cannot separate bb, pow and absorption: the free-fit parameters are degenerate, not a different continuum.
- The pn continuum describes RGS acceptably, with the soft normalisation ~6–35% different. That is a pn/RGS cross-calibration question for B4 (joint fit with a free pn/RGS constant), not a model failure.

Residuals (`rgs/spex/Persistent/check/b1_rgs_persistent_resid.png`):
- Within ~±2σ, runs z = +0.4 (RGS1) / −0.5 (RGS2), no structure at the §1 lines.
- Extreme points (−26 to −50σ) are artefacts: thin bins at mask edges with **zero source counts** (data = −background), whose plotted error is only the background-smoothing error. The C-statistic treats them correctly. Phase C must drop sliver bins next to masked ranges.
- Two moderate deficits in clean channels: RGS1 10.2 Å (−4.8σ, near Ne X Lyβ 10.24 Å) and RGS2 16.76 Å (−5.1σ, near Fe XVII 16.78 Å). The errors here come from observed counts, which exaggerates low-count deficits, and these come out of ~560 bins. **Watch list for Phase C, not detections.**

## Adopted strategy: continuum from pn, frozen in RGS (suggested to Kyle, tested 2026-11-23)

Fit the continuum with pn, then freeze its emission shape in the RGS fits (absorber N_H free, see below) and use RGS only for the detailed narrow-band work (lines, absorbers). Tested on Persistent (`rgs/spex/pnfrozen_{nhfrozen,nhfree}/`): pn N_H(local), bb kT, Γ **and the bb/pow norm ratio** fixed to the pn values; one overall scale (pow norm, bb tied to it) and the RGS2/RGS1 factor free.

| RGS Persistent fit | C | Expected | Free parameters |
|---|---|---|---|
| pn continuum frozen, one scale | **586.9** | 590.0 ± 34.8 | scale, RGS2/RGS1 |
| same + N_H(local) free | 586.6 | 590.3 ± 34.8 | + N_H → 6.5×10²⁰ (pn: 5.9×10²⁰) |
| all free (degenerate) | 573.0 | 588.6 ± 35.0 | 6 |

- RGS/pn scale = **1.02**, RGS2/RGS1 = 0.985. The pn continuum describes RGS within the expected C range.
- **Decision (2026-11-23): N_H(local) is FREE in the RGS fits.** It is not statistically required in Persistent (ΔC = 0.3), but:
  (1) RGS resolves the O K / Fe L / Ne K edges, while pn timing mode does not, and pn's N_H is partly degenerate with the bb/pow shape;
  (2) the absorber must be free in the dips anyway, so all intervals use the same setup;
  (3) it stops small edge mismatches from leaving line-like residuals near 17–18 and 23 Å.
  Check per interval that RGS N_H is consistent with pn's (Persistent: 6.5 vs 5.9 ± 1.6 ×10²⁰ cm⁻²). If not, fit pn+RGS jointly with N_H tied. Later, for the detailed RGS work, free the O/Fe/Ne abundances of the absorber.
- All-free vs frozen: ΔC = 14 for 4 parameters (p ≈ 0.007), a hint of a small soft-band shape difference between pn and RGS. Check the frozen-continuum residuals for a broad trend; if present, allow a smooth correction rather than letting it leak into line fits.
- **Consequences for the plan:**
  - B4 (joint pn+RGS) reduces to this: pn continuum + one pn/RGS constant.
  - Phase C scans RGS with the continuum frozen to pn (plus scale), as the plan already intended.
  - The C4 simulations must draw the pn continuum parameters from the pn fit covariance, so their uncertainty is propagated rather than ignored.

## B3: XSPEC cross-check of pn Persistent (2026-11-23)
`scripts/xspec_cli/absorber_fit_xspec.py`: `TBabs(gal 0.183, frozen) × TBabs(loc) × (bbodyrad + powerlaw)`, abundances `lpgp` (Lodders+09 proto-solar = SPEX default), W-stat, 0.7–8 keV, ftgrouppha-opt grouping. Output `pn/xspec/Persistent/continuum.json`.

| | SPEX | XSPEC |
|---|---|---|
| stat (expected) | C = 68.6 (78.0 ± 12.5) | W = 71.6 (77.0 ± 12.4) |
| N_H,loc (10²⁰ cm⁻²) | 5.9 ± 1.6 | 10.7 ± 2.4 |
| bb kT (keV) | 0.649 | 0.643 (0.628–0.661) |
| Γ | 1.524 | 1.551 (1.505–1.594) |
| without bb | C = 148.9 | W = 228.2 |

Shape agrees within errors; the blackbody is required in both. N_H,loc differs by 1.7σ (TBabs vs SPEX `hot` cross-sections); small against the Galactic 18×10²⁰.

## B5: absorber ladder on the dip intervals (2026-11-23)
Continuum (shape and normalisation) frozen to each code's own Persistent fit; only absorbers free (Caruso et al. 2026 approach). Galactic N_H frozen.
- **M0**: full-covering neutral absorber (SPEX `hot` at 10⁻⁶ keV / XSPEC `TBabs`).
- **M1**: neutral partial coverer (`hot` with `fcov` / `TBpcf`).
- **M2**: M1 × partially covering ionised absorber (`xabs` / `zxipcf`), log ξ ≤ 5.

Scripts: `scripts/spex_cli/absorber_fit.py` (one start point per run) and `scripts/xspec_cli/absorber_fit_xspec.py` (grid of 4 / 12 / 48 start points per model, best kept; each fit in a forked child). Dipping_LowFlux uses 1.0–8 keV, the others 0.7–8 keV.

| Interval | | M0 | M1 | M2 | expected |
|---|---|---|---|---|---|
| Dipping | XSPEC W | 3246 | 390 | **106 (+2.4σ)** | 77 ± 12 |
| | SPEX C | 15900 | 433 | 150 (+5.8σ) | 78 ± 12 |
| Dipping_LowFlux | XSPEC W | 528 | 209 | **82 (+1.3σ)** | 67 ± 12 |
| | SPEX C | 1877 | 325 | 183 | 69 ± 12 |
| Dipping_HighFlux | XSPEC W | 520 | **112 (+3.3σ)** | 107 | 72 ± 12 |
| | SPEX C | 1100 | 138 | 138 (xabs → 0) | 74 ± 12 |
| Shallow | XSPEC W | 252 | 252 | 240 | 81 ± 13 |
| | SPEX C | 320 | 320 | 320 | 82 ± 13 |

XSPEC best-fit absorbers (N_H in 10²² cm⁻², 1σ):

| Interval | neutral partial coverer | second layer (zxipcf) |
|---|---|---|
| HighFlux (M1) | N_H 1.70 ± 0.07, f 0.61 ± 0.01 | not required (ΔW = 5 for 3 parameters) |
| Dipping (M2) | N_H 8.2 ± 0.3, f 0.62 ± 0.03 | N_H 2.0 ± 0.3, log ξ 1.25 ± 0.2, f 0.79 ± 0.06 |
| LowFlux (M2) | N_H 8.8 ± 0.4, f 0.72 (+0.02/−0.05) | N_H 1.08 ± 0.1, **log ξ < −1.27** (neutral), f 0.91 ± 0.02 |

SPEX finds the same structure: LowFlux `xabs` log ξ runs to its lower limit (−2), HighFlux `xabs` N_H → 0, Dipping log ξ = 1.45 ± 0.1.

Interpretation:
- Dips are absorption events. Partial covering is essential: M0 → M1 improves the statistic by 300–2900. M1/M2 reach ≲ 3σ in XSPEC with no change to the intrinsic continuum.
- Absorption deepens smoothly HighFlux → Dipping → LowFlux: N_H 1.7 → 8–9 × 10²², covering fraction 0.6 → 0.7–0.9.
- **The ionised absorber is not robust.** It is needed only in the mixed Dipping average (log ξ ≈ 1.2–1.45). In LowFlux the second layer is neutral; in HighFlux it is absent. The Dipping "ionised" layer probably mimics a superposition of different neutral columns (a mixture of dip depths), not a photoionised absorber. Finer flux slicing would test this.
- **Shallow is not an absorption state.** Its rate is above Persistent (8.55 vs 8.30 c/s) and its fitted N_H,loc is *below* Persistent. Absorption-only fails at 12–13σ in both codes, so the intrinsic continuum varied. Treat it as a second persistent state, or fit with a free normalisation.

### Shallow with a free continuum normalisation
One overall scale free, bb/pow ratio fixed at Persistent (`--free-norm` in both scripts):

| | M0 | M1 | M2 | scale vs Persistent | N_H,loc |
|---|---|---|---|---|---|
| XSPEC W (exp 81 ± 13) | **94 (+1.0σ)** | 91 | 87 | 1.039 | 11.6×10²⁰ (Persistent 10.7) |
| SPEX C (exp 82 ± 13) | 127 (+3.5σ) | 120 | — | 1.038 | 6.6×10²⁰ (Persistent 5.9) |

Shallow is the persistent state about 4% brighter, with essentially the Persistent column; no partial covering or ionised layer is required (XSPEC ΔW = 3 for M1, 7 for M2). Both codes agree on the 3.8–3.9% scale. **Shallow should be treated as a persistent-type interval, not a dip.**

### Is the SPEX–XSPEC offset from the continuum? No.
XSPEC was refitted with the **SPEX** Persistent continuum frozen (converted to XSPEC units, `products/0865600201/phase_b/spex_persistent_cont_xspec_units.json`, `--cont-json --tag _spexcont`):

| W (XSPEC) | own continuum | SPEX continuum |
|---|---|---|
| Dipping M2 | 106.3 | 107.9 |
| LowFlux M2 | 82.3 | 83.6 |
| HighFlux M1 / M2 | 111.7 / 106.5 | 109.7 / 104.7 |
| Shallow M1 (norm frozen) | 252 | 274 |

All absorber parameters agree within 1σ. The dip offset (SPEX higher by ΔC ≈ 25–100) is therefore **not** from the two continua. It is also present for Shallow with only ~10²¹ cm⁻² of absorption (127 vs 94), so it is not mainly high-N_H cross-sections either. It appears in the high-count intervals (Shallow 282k counts) but not in Persistent (129k: 68.6 vs 71.6). Remaining suspects: binning (`obin` vs ftgrouppha opt), and SPEX fitting C-stat to background-subtracted spectra while XSPEC uses W-stat with the background modelled. A same-grouping comparison would settle it.

### Resolved: the offset is SPEX C-stat ignoring background noise
SPEX logs W-stat alongside C-stat. For the same best fits, **SPEX W matches XSPEC W**:

| fit | SPEX C | SPEX W | XSPEC W |
|---|---|---|---|
| Shallow M0 free norm | 126.9 | 94.6 | 94.2 |
| Dipping M2 | 150.2 | 108.0 | 106.3 |
| HighFlux M1 | 138.5 | 108.9 | 111.7 |
| Persistent (B1) | 68.6 | 55.3 | 71.6 |

Minimising W in SPEX (`absorber_fit.py --stat wstat`) gives the same parameters (Shallow N_H,loc 6.68 vs 6.63×10²⁰, scale 1.025) with W = 94.6 and HighFlux W = 108.9. Errors grow by 15–20%.

Cause: SPEX C-stat on a background-subtracted spectrum treats the background as exactly known. In pn timing mode the background region is 7.08× smaller than the source region (BACKSCAL ratio), so the subtracted background carries 7.08² × its raw variance. Predicted excess Σ k²B/N over the grouped bins is 22 (Persistent), 21 (Shallow), 18 (HighFlux), 35 (Dipping), 45 (LowFlux). Observed SPEX C − W is 13, 32, 30, 42 and 70. The predictions match in size and order (largest where the background is a larger fraction, up to 42% of counts in LowFlux bins). Residual differences are from `obin` vs ftgrouppha bins. The remaining N_H,loc difference between codes (Persistent 5.9 vs 10.7 ×10²⁰) is the `hot` vs TBabs cross-sections, not the statistic.

**Consequences:**
- Goodness of fit: compare SPEX **W** (or XSPEC W) with the expected value. SPEX C with pn background is inflated by 13–70.
- Errors and line significances from SPEX C-stat on pn are **too small** (~15–20% on continuum errors). For pn in Phase C use `fit stat wstat`, or calibrate Δstat with simulations that resample the background (already planned in C4).
- RGS uses a smoothed background (near-zero variance by construction; see Phase A), so C-stat is appropriate there. W-stat cannot be used with a smoothed background (not Poisson counts).
- The physics conclusions in B5 are unchanged: both codes and both statistics give the same absorber parameters.

Caveats and open points:
- SPEX C was higher than XSPEC W by ΔC ≈ 25–100. Resolved above: background noise, not physics. XSPEC is the more converged reference (multi-start); SPEX uses one start (from the XSPEC solution for LowFlux and Dipping). SPEX LowFlux M2 (W 113 vs XSPEC 82) is still not at the XSPEC minimum.
- Single-start fits got stuck repeatedly: SPEX M1 initially pinned f = 1 at C = 1877 / 2089. Any further SPEX dip fits need several starts.
- XSPEC `zxipcf` segfaults if a fit steps outside its table (log ξ ≥ 6 or N_H ≤ 0.05×10²²). The script now caps log ξ ≤ 5 and N_H ≥ 0.06; zero crashes in the final run.
- An early SPEX run left `hot` T free (fixed). Its numbers are superseded.

## B5 (RGS): dip intervals with the pn continuum and pn absorber frozen (2026-11-23)
`scripts/spex_cli/rgs_absorber_fit.py`: the RGS Persistent setup (RGS1+2 o1, multi-sector, smoothed background, A3 masks, 7–28 Å, obin, C-stat, 1 thread). Frozen: pn continuum shape, bb/pow ratio, and the pn absorber of the named SPEX run (covering fractions, xabs). Free: overall scale, RGS2/RGS1, local N_H. Output `rgs/spex/<interval>/absorber/pn<tag>/`.

RGS net counts, 7–28 Å, RGS1+2: Persistent 4 550, **Shallow 9 280**, Dipping 1 410, HighFlux 1 290, LowFlux ~100 (background-dominated; not fitted).

| RGS interval | pn absorber frozen | C | expected | N_H,loc RGS | N_H,loc pn | scale RGS (pn) |
|---|---|---|---|---|---|---|
| Shallow | M0, free norm | 645.0 | 610.9 ± 35.4 (+1.0σ) | 8.8 ± 0.8 ×10²⁰ | 6.6 ± 0.2 ×10²⁰ | 1.022 ± 0.023 (1.038) |
| HighFlux | M1 (f = 0.56) | 564.6 | 557.0 ± 31.8 (+0.2σ) | 1.71 (+0.42/−0.35) ×10²² | 1.64 ×10²² | 1.03 ± 0.07 (1.00) |
| Dipping | M2 (f = 0.67, xabs) | 495.3 | 542.4 ± 33.8 (−1.4σ) | 4.9 (+2.2/−1.1) ×10²² | 6.5 ×10²² | 0.94 ± 0.06 (1.00) |

- The pn dip absorbers describe the RGS dip spectra with no further changes. Local N_H agrees with pn in HighFlux and Dipping (≤1.5σ), and the scale stays within 6% of the pn value.
- Shallow: RGS prefers a slightly higher column than pn (8.8 vs 6.6 ×10²⁰, ~2.7σ). Persistent showed the same direction (6.5 vs 5.9). This is the pn/RGS N_H point flagged under "Adopted strategy". Small, but if it persists, use a joint pn+RGS fit with N_H tied, or free the O abundance.
- **For the line search:** Shallow is a persistent-type state (B5 pn) with twice Persistent's RGS counts. Persistent + Shallow together give ~13 800 net RGS counts, about 3× Persistent alone. Combine them (joint fit, own scale each) in Phase C.

## Broad-band residual check: RGS Persistent, pn continuum frozen (2026-11-23)
`rgs/spex/pnfrozen_nhfree/resid/` (refit reproduces C = 586.59; `plot adum` dump; `broadband_ratio.png`). Data/model in 2 Å bands, sliver bins (< 0.015 Å) dropped, dead-CCD bands (RGS1 11–13 Å, RGS2 21–23 Å) excluded:
- mean ratio 0.994; linear slope −0.033 ± 0.042 per 10 Å (−0.8σ); over 7–24 Å −0.082 ± 0.046 (−1.8σ).
- χ² about the mean: RGS1 7.5/9; RGS2 21.8/9, driven by 25–27 Å (ratio 1.95 ± 0.32, +3.0σ; RGS1 there +1.2σ) and 15–17 Å (−2.2σ).
- **No broad soft-band trend:** no smooth correction is needed. The RGS2 excess at > 25 Å lies past the O K edge, where the source is weak and the smoothed background dominates. Watch it (O abundance / background) but do not model it now.

## Phase C baseline: joint Persistent + Shallow RGS fit (2026-11-23)
`scripts/spex_cli/rgs_joint_fit.py` → `rgs/spex/joint_Persistent_Shallow/baseline/`. Four instruments (RGS1/RGS2 × Persistent/Shallow), one shared model: pn continuum shape and bb/pow ratio frozen; local N_H and overall level free and shared. Every instrument except RGS1-Persistent has a free normalisation. A3 masks are re-mapped to all four; smoothed background, 7–28 Å, obin, C-stat.

| | value |
|---|---|
| C (expected) | **1234.9** (1201.7 ± 49.7, +0.7σ) |
| N_H,loc (shared) | 8.0 ± 0.6 ×10²⁰ cm⁻² |
| level (pow norm) | 1.053 ± 0.029 |
| RGS2/RGS1 Persistent | 0.984 |
| Shallow scale RGS1 / RGS2 | 0.944 / 0.963 |

- **Why Shallow is fainter in RGS but brighter in pn:** raw net RGS rates Shallow/Persistent are 0.956 (RGS1) and 0.977 (RGS2), while pn is 1.03. So Shallow carries slightly more soft absorption, consistent with its small dips (segments B and A are harder). This, and not pn/RGS calibration, explains why RGS Shallow alone wanted a higher N_H (8.8 vs 6.5 ×10²⁰).
- **Shared N_H is acceptable:** the separate fits sum to 586.6 + 645.0 = 1231.6 on identical binning (expected 1201.2), so sharing N_H costs ΔC = 3.3 for 1 parameter (~1.8σ).
- Residuals (`phase_b/figures/rgs_joint_ratio.png`, data/model in 0.5 Å bins): flat within ~10% at 7–20 Å in both intervals; noisy above 22 Å with the known weak excess past the O K edge. Watch: RGS1-Shallow 16.75 Å high (1.31 ± 0.11), near the RGS2-Persistent deficit at 16.76 Å (Fe XVII 16.78 Å).
- **Interval decision (2026-11-23, with Kyle):** Persistent stays a separate interval because it is the most stable (1.6% rms vs 3–8% in Shallow segments). Shallow's small dips are ~2% of its counts (3σ rate cut) and are kept. Lines are searched in the joint fit, and every candidate must be checked in Persistent and Shallow separately (and with the 3σ small-dip cut as a robustness test).
- **Mask-edge sliver bins:** handled in the scan, not in the data. Trial lines within 0.05 Å of a mask edge are skipped.

## Phase C2–C4: RGS blind line scan and global significance (2026-11-23)
**Scan** (`scripts/spex_cli/rgs_line_scan.py`, SPEX, on the joint Persistent+Shallow baseline): 0.02 Å grid over 7–28 Å (1049 points), FWHM 100 / 1000 / 3000 km/s. Continuum and normalisations frozen; only the Gaussian norm is free and may be negative. The line is created before `sector copy 1` and coupled to sector 2, with the negative range set in **both** sectors (sector 2 defaulted to a lower limit of 0). Points within 0.05 Å of a mask edge are flagged, not skipped (28% of the grid; skipping would lose ~14 Å). Output `rgs/spex/joint_Persistent_Shallow/scan/`, figure `phase_b/figures/rgs_line_scan.png`.

**Fast re-implementation for simulations** (`scripts/spex_cli/fast_line_scan.py`): counts from the `.spo` files, the baseline model per channel from a SPEX dump, line templates folded through the `.res` response × absorber transmission T(E) from SPEX. Validation against the SPEX scan: baseline C 1234.91 exactly; ΔC agrees to median 0.003–0.009, ≤0.1 everywhere except ≤0.6 for 3000 km/s at the Fe L edge (17.38 Å) and ≤0.5 at the O I line (23.4–23.6 Å), only where ΔC ≤ 3.5. 0.4 s per scan instead of ~20 min.

**SPEX artefact found:** `hot` at 10⁻⁶ keV gives a **negative absorbed flux** at the O I 1s–2p core (23.49–23.53 Å; 3.2 eV of the feature's 6.6 eV equivalent width, min T = −7.6). Same at 5×10⁻⁴ keV; at 2×10⁻³ keV the absorber is no longer neutral (Fe L T 0.46 → 0.62). After the RGS LSF the folded model stays positive (a ~50% dip over ~0.1 Å, RGS1 only), so the effect is confined to ~5 RGS1 bins at 23.5 Å. T is clipped to [0, 1] in the fast templates. Worth a SPEX bug report; consider an alternative Galactic absorber for the final continuum.

**Self-tests** (`scripts/spex_cli/check_look_elsewhere.py`, 300 noise-only fakes):
- local null at fixed λ follows χ²₁: P(ΔC > 2.71/3.84/6.63/9) = 10.2/5.10/1.03/0.28% vs 9.97/5.00/1.00/0.27%; mean ΔC 1.01; emission fraction 0.49;
- fakes' baseline C 1204 ± 49 vs SPEX expected 1202 ± 50; real data +0.6 sd;
- free fits converge exactly. 0.09% end on the μ ≥ 0 boundary (absorption into zero-count bins), 51 of 54 at mask-edge sliver bins; they move the 95th percentile of the noise maximum from 13.1 to 13.5 only;
- injected lines are recovered with the expected ΔC.

**Simulations:** 1020 noise-only spectra from the baseline, continuum level drawn from its error (2.7%), instrument norms scattered by 2%, each instrument's scale refitted before scanning. Not included: refitting N_H per fake, and background resampling (smoothed background treated as known, as in the fit). Both make the fakes slightly too clean, so p-values are slightly optimistic.

| noise maximum ΔC (50/90/99%) | emission | absorption |
|---|---|---|
| 100 km/s | 8.3 / 11.9 / 16.1 | 9.0 / 12.6 / 17.2 |
| 1000 km/s | 7.9 / 11.5 / 15.7 | 8.5 / 12.3 / 17.0 |
| 3000 km/s | 6.9 / 10.1 / 14.3 | 7.3 / 10.9 / 15.8 |
| any width, either sign | 10.2 / 13.7 / 18.2 | |

**Result (`global_significance.py`): no significant line.** Strongest feature: broad emission at 25.86 Å, ΔC = 15.3 (3000 km/s), global p = 0.007 for the same width and sign (2.5σ), 0.018 any width (2.1σ), **0.053 for the whole search (1.6σ)**. Excluding mask-edge positions: ΔC 13.5, whole-search p = 0.091 (1.3σ). Unresolved emission at the same place: p_whole = 0.24. Best absorption: 13.7 Å, ΔC ≤ 10.2, p_whole ≥ 0.50. The 25.9 Å feature lies past the O K edge where the background dominates and RGS2 showed a broad +3σ excess (25–27 Å); it sits on a mask edge and has no rest-frame identification. It is not a candidate.

## Phase C5: equivalent-width limits on the §1 lines (2026-11-23)
`scripts/spex_cli/line_upper_limits.py` (real data, joint Persistent+Shallow RGS baseline frozen, fast code). At each rest wavelength: best-fit EW, then the 90% interval from ΔC = 2.706 (XSPEC `error` convention). EW = line flux / continuum flux density, made independent of masks: line counts from the unmasked response × absorber transmission; continuum counts/Å from used channels within ±0.1 Å; both summed over the RGS that see the line. Positive = emission. Output `fast/line_upper_limits.json`.

| line | λ (Å) | RGS | best EW (mÅ) | ΔC | 90% range (mÅ), unresolved |
|---|---|---|---|---|---|
| N VII Lyα | 24.78 | 2 | +143 | 2.9 | +5 … +318 |
| O VII r | 21.60 | 1 | −65 | 0.7 | −164 … +72 |
| O VII i | 21.80 | 1 | +61 | 0.5 | −74 … +246 |
| O VII f | 22.10 | 1 | +154 | 2.4 | −8 … +356 |
| O VIII Lyα | 18.97 | 1+2 | +34 | 1.4 | −13 … +88 |
| Fe XVII | 17.05 | 2 | −65 | 4.7 | −102 … −17 |
| Fe XVII | 15.01 | 1+2 | −29 | 3.4 | −51 … −3 |
| Ne IX r | 13.45 | 2 | −15 | 0.5 | −45 … +20 |
| Ne X Lyα | 12.13 | 2 | +0.5 | 0.0 | −28 … +33 |
| Mg XI r | 9.17 | 1+2 | −9 | 0.6 | −28 … +11 |
| Mg XII Lyα | 8.42 | 1+2 | +30 | 5.4 | +9 … +53 |

1000 km/s widths give nearly the same ranges (table in the JSON). 90% emission photon-flux limits are 0.6–3.3 ×10⁻⁵ ph cm⁻² s⁻¹ (absorber-corrected). **Superseded 2026-12-08: 0.8–15 ×10⁻⁵; see Correction (2026-12-08).**

- Mistakes caught while building this, and fixed: (1) the continuum density was first divided by the summed widths of all four spectra' bins (4× too low); (2) obin bins spanning masked columns understated the density (RGS1 at 18.97 Å: 27.5 vs 61 counts/Å). Final densities match the per-channel model to <2% where no masks intervene.
- No line is required at its rest wavelength (all ΔC < 6, local < 2.4σ).
- **Watch list (local only, not detections):** Fe XVII absorption at **both** 15.01 Å (ΔC 3.4) and 17.05 Å (ΔC 4.7), plus the earlier RGS2-Persistent deficit at 16.76 Å (Fe XVII 16.78). Three lines of one ion all leaning to absorption is a pattern worth one targeted test: fit the Fe XVII lines together (one ion, one velocity), which costs few trials. Mg XII Lyα leans to emission (ΔC 5.4).
- The limits are relative to the Persistent+Shallow continuum. For comparison with the 2019 detections (Buisson+2020: N VII, O VII, O VIII in emission), convert to the same EW convention and continuum state.

## Targeted test: Fe XVII absorption (2026-11-23)
`scripts/spex_cli/fe17_absorption_test.py`. One absorber of one ion: the four strong Fe XVII lines (3C 15.014, 3D 15.261, 3F 16.776, 3G 17.051 Å; f ≈ 2.31, 0.59, 0.10, 0.12) with EW ratios fixed by the optically thin (EW ∝ f λ²) or saturated (EW ∝ λ) limit, one free EW. Trials: shift −1000…+1000 km/s (100 km/s steps) × FWHM 100/1000 km/s × both limits = 84. 2000 noise-only simulations with identical trials.

| model | best ΔC (absorption) | EW(3C) | 90% limit EW(3C), at rest |
|---|---|---|---|
| thin, 100 km/s | 3.80 (at +300 km/s) | −28 mÅ | > −48 mÅ |
| thin, 1000 km/s | 3.74 (at +400 km/s) | −30 mÅ | > −51 mÅ |
| saturated, 100 km/s | 1.60 | −10 mÅ | > −20 mÅ |
| saturated, 1000 km/s | 1.77 | −11 mÅ | > −22 mÅ |

- **Global p = 0.10 (1.3σ)**; noise-only maximum over the same trials: median 0.65, 90% 3.81, 99% 8.11.
- **No Fe XVII absorber.** Fitted independently at rest, the lines give 15.01: −29 mÅ (ΔC 3.6); 15.26: −5 (0.1); 16.78: **+45 mÅ emission** (ΔC 4.4); 17.05: −64 mÅ (4.7). The 17.05 Å dip is far too strong for any physical ratio to 15.01 (thin: 15× weaker; saturated: ≤1.1×). In the joint spectrum 16.78 Å is in emission: the RGS2-Persistent deficit is outweighed by the RGS1-Shallow excess. The "pattern" is uncorrelated fluctuations. The quotable result is the limit EW(3C) > −48 mÅ (thin) / > −20 mÅ (saturated), 90%.

## pn Fe K search (2026-11-23)
`scripts/xspec_cli/pn_fek_scan.py`. pn Persistent + Shallow (data groups 1, 2), 0.7–8 keV, W-stat. Continua frozen at the XSPEC fits (Shallow: its own N_H and scale, Persistent shape). Gaussian shared, norm may be negative. Per-bin S, B, exposures and folded model/templates exported from XSPEC; scan and simulations in numpy with W-stat (background profiled per bin). **Validated: baseline W 165.760 = XSPEC; line norms and ΔW identical to XSPEC fits at 6.70, 6.97 and 6.40 keV.** Grid 5.5–8.0 keV in 0.05 keV steps, σ = 0 and 0.1 keV. 2000 simulations resample source and background and refit each group's level.

- **Targeted Fe XXV Heα + Fe XXVI Lyα absorption** (common velocity −5000…+1000 km/s, two free norms): ΔW 1.37, p = 0.60. **No Fe XXV/XXVI absorption** in Persistent + Shallow.
- Emission: best ΔW 3.2 (6.45 keV), p_whole ≈ 0.7. No Fe Kα needed.
- **Absorption at 7.80 keV: ΔW 13.6 (σ = 0) / 14.1 (σ = 0.1 keV), whole-search p = 0.0045 / 0.0035 (2.6–2.7σ). Not a candidate:**
  - it is the last two Shallow bins (7.61–7.91 keV, residuals −2.6σ, −2.9σ) at the band edge; the scan keeps ΔW ≈ 10 for a "line" at 8.00 keV, beyond the data;
  - absent in Persistent (ΔW 0.2); Shallow alone 17.2;
  - no partner lines (Fe XXV/XXVI at rest or at the matching velocity, ~7.5 keV);
  - **it is mostly Shallow's continuum shape.** Freeing Shallow's Γ, kT and N_H over 0.7–10 keV improves the baseline by ΔW 28.8 (Γ 1.551 → 1.643), and the line drops to ΔW 8.9 (local ~3σ, before trials). Over 0.7–8 keV with free shape: 14.2;
  - above 8 keV Shallow's residuals stay negative (8.30 keV −3.2σ, 8.46 −3.0σ, 9.14 −2.8σ), a broad deficit that a narrow line cannot make; it lies between the instrumental Ni Kα 7.47 / Cu Kα 8.04 / Zn Kα 8.64 keV background lines;
  - background checks: Shallow's own background (0.41 ×10⁻³ c/s/column, 7.6–8.0 keV) matches the eclipse source-column background (0.39 ± 0.07); Persistent's is lower (0.28). Using the summed Persistent+Shallow background, Shallow keeps ΔW 15.4. So it is not a Shallow background fluctuation, as first suspected.
- **Method lesson:** for pn line scans each interval needs its own fitted continuum shape. "Shallow = Persistent × 1.04" was adequate for the dip modelling (0.7–8 keV) but leaves a high-energy slope difference that a scan reads as an edge "line". Redone below (version 2), which supersedes this section's numbers.
- Bug caught: after `AllData -= n`, PyXspec resets the Gaussian norm's lower limit to 0 (negative values blocked); re-set the range after any data change.

## pn Fe K search, version 2: per-interval continuum + background systematics (2026-11-23)
`scripts/xspec_cli/pn_fek_freecont.py` (outputs `pn/xspec/fek_freecont/<inst|noinst>_<own|eclipse|pooled>/`). **Supersedes version 1.**

Setup:
- 0.7–10 keV, W-stat, Persistent + Shallow.
- Each interval has its own XSPEC best-fit continuum: loc N_H, kT, bb norm, Γ, pow norm, so 10 parameters.
- In every line fit, on the data and on every fake, those 10 parameters are refitted with the line. The model is linearised around the XSPEC best fit: μ = μ₀ + Σ pₖ ∂μ/∂θₖ, with derivatives from XSPEC.
- **Validated against full non-linear XSPEC fits (line + all continuum parameters free): ΔW agrees to ≤ 0.02; baseline W equal to 3 decimals.**

**What extending to 10 keV exposed: a background systematic, not a line.**
- With per-interval continua over 0.7–10 keV, the scan finds "absorption" at 8.35 keV with ΔW 24.
- With the 81-ks pooled RAWX 2–4 background, which has less Poisson noise, it gets stronger (ΔW 31). So it is systematic, not a background fluctuation.
- With the eclipse-totality spectrum of the **source** columns as background, it disappears.
- Count rates per unit area, 8.2–8.5 keV (10⁻¹⁰ c/s/BACKSCAL):
  - background columns: Shallow 6.1 ± 0.7, Persistent 5.0 ± 0.9;
  - source columns in totality: 3.7 ± 0.6.
- The CCD-edge background columns carry more instrumental line emission (Ni Kα 7.47, Cu Kα 8.04, Ni Kβ 8.26, Zn Kα 8.63, Cu Kβ 8.90 keV) than the source columns. Scaled ×7, that over-subtracts. The version-1 feature at 7.8 keV is the same effect plus the continuum-shape mismatch.
- **Remedy (default):** unresolved nuisance Gaussians at 7.47, 8.04, 8.26, 8.63, 8.90 and 9.57 keV.
  - Each has one free norm, of either sign, shared by the two intervals, and sits in the XSPEC model, so the expansion point is the exact non-linear fit.
  - They are refitted in the data and in every fake.
  - With the edge-column backgrounds all six norms come out negative (largest at 8.26 keV), as expected for over-subtraction; with the eclipse background they are mixed in sign.
  - They improve the baseline by ΔW 24 (own background) and 38 (pooled).
  - The blind grid stops at 7.3 keV, below the first instrumental line.
- Continuum with nuisance terms (own background): Persistent Γ 1.57, kT 0.65, N_H(loc) 0.117; Shallow Γ 1.60, kT 0.68, N_H 0.137 (10²² cm⁻²).

Grid 5.5–7.3 keV in 0.05 keV steps, σ = 0 and 0.1 keV. **10 000 simulations**, with source and background resampled and the 16 nuisance parameters refitted in each fake (median refit gain 15.5, as expected).

| test | own bkg (default) | pooled bkg | eclipse bkg |
|---|---|---|---|
| targeted Fe XXV + XXVI absorption, v = −5000…+1000 km/s | ΔW 0.64, **p = 0.76** | 1.05 | 1.16 |
| strongest absorption, blind (≤ 7.3 keV) | ΔW 0.44 (7.15 keV) | 0.68 | 0.89 |
| strongest emission, blind | ΔW 5.45, 6.40 keV σ 0.1 (p_same 0.12, p_whole 0.28) | 7.9 (6.45 keV) | 4.3 (5.7 keV) |

**90% EW limits** (ΔW = 2.706, continuum and nuisance terms profiled; unresolved; relative to the exposure-weighted continuum):

| line | at rest (own) | own, worst over −5000…+1000 km/s | eclipse bkg, worst | pooled bkg, worst |
|---|---|---|---|---|
| Fe XXV Heα 6.700 | −14.0 < EW < +13.6 eV | −14.0 eV | −22.6 eV | −9.7 eV |
| Fe XXVI Lyα 6.966 | −13.6 < EW < +15.8 eV | −20.1 eV (at −5000 km/s) | −25.8 eV | −20.2 eV |

Conclusions:
- **No Fe XXV or Fe XXVI absorption** in pn Persistent + Shallow, under every background choice.
- Conservative 90% limits: **|EW(Fe XXV abs)| < 23 eV, |EW(Fe XXVI abs)| < 26 eV** (worst case over backgrounds and velocities); nominal ≈ 14 eV at rest.
- Fe Kα emission: a weak, background-dependent hint at 6.4 keV (p_whole 0.28). Not a detection.
- **Lessons for any pn line fit:**
  - per-interval continuum;
  - instrumental-line nuisance terms (or a background from the source columns);
  - check every result with `--bkg eclipse` and `--bkg pooled`.
- Version 1's frozen-shape scan and its 7.8 keV "feature" are superseded.

## RGS with the continuum shape free within the pn constraint (2026-11-24)
Until now the RGS scan froze the continuum shape (bb kT, Γ, bb/pow ratio) at pn Persistent for both intervals, so the shape uncertainty was not propagated. Now every fit refits **12 nuisance parameters** together with the line, on the data and on every fake:
- the overall level and three instrument normalisations;
- per interval (Persistent, Shallow): local N_H (free), bb kT, Γ and the bb/pow ratio.

**pn prior** (`scripts/xspec_cli/pn_shape_prior.py`):
- Source: the pn v2 W-stat likelihood (0.7–10 keV, own background, nuisance lines). Its Hessian gives a Gaussian prior on (kT, Γ, ln r) per interval, with N_H, level and nuisance lines marginalised. It stands in for a joint pn+RGS fit.
- Check: it reproduces the XSPEC W (177.828).
- 1σ, Persistent / Shallow: kT 0.017 / 0.015 keV, Γ 0.041 / 0.026, ln r 0.23 / 0.16. Within each interval Γ and ln r are correlated at −0.96.
- Centring: Persistent sits at the SPEX pn fit (the RGS baseline). Shallow is offset by the pn differences: ΔkT +0.032, ΔΓ +0.032, Δln r −0.31.

**Linear model, re-centred** (`scripts/spex_cli/rgs_shape_freedom.py`, modes `converge`, `validate`, `scan`, `simulate`, `limits`):
- μ = μ₀ + Σ pₖ ∂μ/∂θₖ. Derivatives are central differences from SPEX channel dumps.
- The expansion point is moved, per interval, to the fit without a line (Gauss–Newton with SPEX in the loop). It converged in 3 iterations; the shifts were < 0.01 step at the end.
- The ratio is parametrised as x = r/r₀ − 1, which makes the bb term exactly linear. Using ln r was badly non-linear: ±6–8 in C at 1σ.
- Validation:
  - linear vs exact SPEX dumps: ≤ 0.15 in C per parameter at ±1σ, ≤ 0.8 at ±2σ;
  - a kT × x cross term gives −3.0 / −0.9 at the joint (1, 1, −1, 1)σ corner;
  - with nothing free, it reproduces the frozen scan exactly; fits from different starting points agree.
- Posterior widths: the shape parameters are prior-dominated (0.5–1σ of the prior). N_H is ±1.4 / 1.0 ×10²⁰ cm⁻² once split by interval.
- Effect of a line: a strong trial line moves the nuisance parameters by ≤ 0.9 step in N_H and ≤ 0.14 in shape, so the linearisation error on ΔC is ≲ 0.1.

**Fit without a line:** C = 1229.3, plus 2.5 from the prior, against 1234.9 frozen. That is ΔC ≈ 3 for 8 extra parameters, so the data do not demand shape freedom. Pulls on the prior are all ≤ 1.1σ. N_H is 5.2 (Persistent) and 9.0 (Shallow) ×10²⁰ cm⁻², compared with 8.0 shared.

**Result: continuum-shape freedom changes nothing.**
- **Scan:** ΔC(free) − ΔC(frozen) has median +0.01 (5–95%: −0.1 to +0.25). The 25.86 Å broad emission goes from 15.29 to 15.39.
- **EW limits** (`fast/shape/line_upper_limits.json`): they shift by ≲ 4 mÅ. N VII at 100 km/s is now −1 … +315 mÅ, so it is no longer weakly required. Fe XVII 17.05 is −104 … −19, and Mg XII is +10 … +56.
- **Simulations:** parametric bootstrap. Truth is the fit without a line, RGS counts are Poisson, and the pn prior centre is redrawn from N(truth, pn covariance) in every fake.
  - **n = 10 008** (18 seeds; simulations run on the home disk and copied back).
  - Noise maximum, any width and either sign: 10.5 / 14.3 / 19.0 (50/90/99%). Frozen-shape simulations gave 10.2 / 13.7 / 18.2: slightly higher, as expected with more freedom.
  - The 25.86 Å feature: p = 0.009 ± 0.001 for the same width and sign (2.4σ), 0.024 for any width, **0.063 for the whole search (1.5σ)**. The frozen-shape value was 0.053. Without mask-edge positions: 0.12. Unresolved emission at the same place: p_whole 0.28.
  - Best absorption: 13.7 Å, p_whole ≥ 0.53. **Final: no significant line, with the continuum shape free.**
- A `--nh shared` variant (one N_H for both intervals, as in the frozen baseline) is available; not run.

## Targeted velocity windows at the §1 lines (2026-11-24)
`scripts/spex_cli/rgs_targeted_windows.py`, using the free-shape model above. Two tests, each with its own noise-only simulations (n = 6 000). Velocity is positive for redshift.

**(a) Per-line windows:**
- Each §1 RGS line over v = −3000 … +3000 km/s (100 km/s steps), FWHM 100 and 1000 km/s, one amplitude of either sign.
- p_window: the same line and sign. p_set: the maximum over all 11 lines and both signs, which is the targeted search as a whole. The noise maximum for the set is 7.0 / 10.9 / 15.6 (50/90/99%).

| line, sign | ΔC | v (km/s) | FWHM | EW (mÅ) | p_window | p_set |
|---|---|---|---|---|---|---|
| Mg XII Lyα em | 9.48 | +2800 | 100 | +41 | 0.005 (2.6σ) | **0.19** |
| N VII Lyα em | 7.43 | −2700 | 100 | +160 | 0.032 | 0.43 |
| Fe XVII 17.05 abs | 5.20 | −200 | 100 | −71 | 0.090 | 0.82 |
| Fe XVII 15.01 abs | 4.56 | +700 | 1000 | −35 | 0.108 | 0.91 |
| all others | ≤ 3.3 | | | | ≥ 0.22 | 1.0 |

**(b) The 2019 set at a common velocity:**
- Lines: N VII, O VII r/i/f and O VIII, each with its own amplitude.
- Result: ΔC 12.8 (100 km/s, v = −2800) and 11.3 (1000 km/s, v = +700). **p = 0.23.** At v = 0: ΔC 7.7 / 7.8, p = 0.18 / 0.17 (100 / 1000 km/s). The fitted EWs have mixed signs.

**No targeted line is significant.** The two strongest window maxima sit within 300 km/s of the window edge, at the wings of the search.

## Comparison with the 2019 RGS lines and NICER Fe XXVI (2026-11-24)
**2019 RGS** (`scripts/spex_cli/rgs_2019_comparison.py` → `fast/shape/comparison_2019.json`). The reference is Buisson et al. 2020 (MNRAS 498, 68), Table 1: combined 0831791201 + 0831791701, 90% credible intervals, photon fluxes.
- 2019 values: N VII 9 (−4, +5), O VII 13 (−8, +9), O VIII 8 (−7, +10) ×10⁻⁶ ph cm⁻² s⁻¹, at v = +650 / +450 / +400 km/s. All unresolved (< 1600 km/s).
- Test: the 2020 flux at the 2019 velocity and at rest, with the continuum free. Two measures: the profiled ΔC at the 2019 flux, and z = (F₂₀₁₉ − F₂₀₂₀)/√(σ₂₀₁₉² + σ₂₀₂₀²).

| line (2019 velocity, 100 km/s) | 2020 flux, 90% (10⁻⁶) | 2019 | ΔC at 2019 flux | z |
|---|---|---|---|---|
| N VII Lyα | +11.2 [+1.8, +22.9] | 9 | 0.13 | −0.3 |
| O VIII Lyα | +5.7 [−1.2, +13.6] | 8 | 0.24 | +0.4 |
| O VII f | +13.3 [+1.2, +28.7] | 13 | 0.00 | 0.0 |
| O VII r+i+f, equal | +5.8 [−12.9, +27.8] | 13 | 0.32 | +0.5 |
| O VII r | −2.4 [−11.5, +9.7] | 13 | 4.14 | +1.7 |
| O VII i | −9.5 [−17.2, +5.1] | 13 | 5.34 | +2.2 |

- **Superseded 2026-12-08:** Buisson's fluxes are observed (not absorber-corrected) and the 2020 fluxes here used a wrong transmission; see Correction (2026-12-08) for the like-for-like table.
- **The 2020 spectrum is consistent with the 2019 line emission at the same photon flux.** It is not sensitive enough to detect those lines on its own. FWHM 1000 km/s and v = 0 give the same picture.
- The only tension arises if the 2019 O VII flux was all in r or i, as the high-density conclusion of Buisson et al. implies. In 2020 the forbidden line is the strongest O VII component. At ≤ 2.2σ local, this is a watch item, not a result.
- Caveat: same-flux comparison. The 2019 state was L ~ 2×10³⁸ erg s⁻¹ with a bb-dominated soft band; the line emitter need not scale with the continuum.

**NICER Fe XXVI** (Asai et al. 2024, PASJ; arXiv:2401.09664). Absorption EW 17 ± 5 eV and Fe XXV < 3 eV, from 35 ObsIDs on 2020 March 3–29. That range **includes this observation** (March 26).
- Our pn v2 Fe XXVI EW (Persistent + Shallow): +1.2 eV at rest, 90% −13.6 … +15.8 (own background).
- Tension with −17 ± 5, assuming ±5 is 1σ: **1.8σ** (own background), 1.1σ (eclipse), 2.0σ (pooled); 0.7–1.9σ over v = −5000 … 0 km/s.
- Not a contradiction. NICER averages a month and may include dips, whereas our pn test excludes them. If NICER's error is 90%, the tension is ~2.5σ.
- Natural next test: Fe K on the pn dip intervals.

## Line-recovery check: the 2019 observations through the same pipeline (2026-11-27)
`scripts/spex_cli/rgs_2019_check.py` (modes stage → fit → dumps → validate → scan → simulate → significance → lines). Workspace `products/2019_joint/rgs/spex/joint_O1201_O1701/`. Results page: https://claude.ai/artifact/9aeUu5cNGbQxCmgQ9rp8bk (figures: `scripts/plots/make_2019_check_figures.py`, `make_interval_figure.py`).
- **Data.** 0831791201 (2019-03-23, 58.1 ks) and 0831791701 (2019-04-13, 44.9 ks); ObsIDs confirmed in the XSA. Whole observations, no flare filtering, as Buisson et al. 2020 (arXiv:2007.14407). `03b_extract_rgs_time_spectra.sh` with `RGS_INTERVALS=Full`, smoothed background (tests pass), A3 masks (`a3_rgs_mask.py` now globs the rgsproc names; the source-list id is 003 in 2019), SPEX port. RGS1+2 order 1, 7–28 Å, obin, C-stat. Buisson et al. also used order 2 and fitted lines on a local ±2 Å power law (MCMC, free width and velocity).
- **The 2019 source is ~5× fainter in the RGS than in 2020**, and 75–85% of the counts above 19 Å are background.
- **Continuum (RGS only; no pn prior).** Galactic N_H 1.83×10²¹ fixed; local absorber; one model for both observations, free normalisation per spectrum. bb alone: C 1317 vs 1106 ± 48. Partial covering or a free Galactic column don't help (both drive the absorption to zero). **Adopted: bb + pow**, kT 0.36 (+0.03/−0.02) keV, Γ 4.3 ± 0.8, C 1247 vs 1102 ± 48 (+3.0σ). The long-wavelength residuals are narrow (O VII 21.5–22.0 Å +4.7σ, N VII 24.5–25.0 Å +3.9σ): mostly the lines themselves.
- **Validation.** Fast C = SPEX C (1246.95); line ΔC within 0.1 of SPEX at 14 test points. `fast_line_scan.Setup` now takes `inst=[(rgs, interval), ...]` (2020 C unchanged).
- **Blind scan: the two highest peaks in 7–28 Å are Buisson et al.'s lines.** O VII i at 21.83 Å, ΔC 51; N VII at 24.84 Å (+700 km/s), ΔC 42. 6 000 noise-only simulations: 99% of noise maxima < 18.9, so **p < 2×10⁻⁴ (> 3.6σ, simulation-limited)** for both. Both are flagged near a mask edge; per spectrum: O VII i is strongest in 0831791701 RGS1 (ΔC 38, no mask within 0.1 Å), N VII mostly in 0831791701 RGS2 (ΔC 31). O VIII: ΔC 9.9, blind p 0.57, ~3σ as a targeted line.

| line (2019 velocity, FWHM 100) | 2019 here | Buisson 2019 | 2020 (P+S) | z(2019−2020) |
|---|---|---|---|---|
| N VII Lyα | 15.9 [10.9, 21.6] | 9 (−4/+5) | 11.2 [1.8, 22.9] | +0.6 |
| O VIII Lyα | 5.2 [2.3, 8.4] | 8 (−7/+10) | 5.7 [−1.2, 13.6] | −0.1 |
| O VII r | 8.0 [2.4, 14.9] | – | −2.4 [−11.5, 9.7] | +1.3 |
| **O VII i** | **29.4 [20.6, 39.4]** | – | **−9.5 [−17.2, 5.1]** | **+3.7** |
| O VII f | 1.7 [−3.2, 8.2] | – | 13.3 [1.2, 28.7] | −1.4 |
| O VII r+i+f | 31.0 [20.7, 42.5] | 13 (−8/+9) | 5.8 [−12.9, 27.8] | +1.7 |

Fluxes in 10⁻⁶ ph cm⁻² s⁻¹, absorber-corrected, 90%. Buisson et al. give one O VII value without naming the triplet member. **Superseded 2026-12-08: these fluxes used a wrong transmission (too low by ×2–4.6); corrected table and z in Correction (2026-12-08).**
- **Sensitivity.** A 10⁻⁵ ph cm⁻² s⁻¹ unresolved line gives ~6× more ΔC in 2019 than in 2020 (N VII 25 vs 4.2; O VIII 44 vs 5.8; O VII i 11 vs 1.5). The 2019 fluxes would give ΔC ≈ 11 (N VII), 1.6 (O VIII) and 13 (O VII i) in the 2020 P+S spectrum.
- **Conclusions.** (1) The method recovers the 2019 lines blind. (2) The 2020 non-detections of N VII and O VIII are a sensitivity limit: same flux both years. (3) O VII changed: in 2019 almost all in i (f/i ≈ 0.06, G ≈ 4: dense, photoionised; Buisson n_e > 4×10¹⁰ cm⁻³), in 2020 i absent and f leaning positive. The total O VII flux changed by only 1.7σ; the triplet ratio changed. **Revised 2026-12-07 (next section): with the velocity free, the change in O VII i is 2.4–2.7σ, not 3.7σ.**
- **Caveats.** Fixed line width and velocity (narrower errors than Buisson's); the same absorber correction assumed in both years (T ≈ 0.5–0.6 at the lines); 2019 continuum +3σ; simulations refit only the normalisations.

## 2020 lines interval by interval: Persistent, Shallow, Dipping (2026-11-27)
`scripts/spex_cli/rgs_intervals_2020.py` (modes stage → check → lines → scan → simulate → significance). Output `products/0865600201/rgs/spex/intervals/`; dip baseline staged as `joint_Dipping/` from `Dipping/absorber/pnM2` (pn M2 absorber frozen; fast C = SPEX C 495.31; absorbed line templates within 0.05 in ΔC of SPEX). The previous 2020 results used Persistent + Shallow only (49 of 85 ks); the 2019 spectra above are unfiltered.
- **Subsets:** P, S, D, PS, PSD. In the dip spectrum the line is either absorbed by the dip absorber (variant abs: compact emitter, T 0.30–0.36 at the lines) or not (variant unabs: extended emitter, the P/S T of 0.58–0.71).
- **The dips show no line.** N VII in the dips −2 [−8, 8] (unabs) / −3 [−13, 13] (abs); O VIII −1 [−6, 6] / −1 [−11, 11]; O VII i 6 [−7, 29] / 10 [−13, 52]. Adding the dips lowers the joint fluxes (N VII 11 → 5–8).
- **Superseded 2026-12-08 (now ~1.7σ, not excluded; see Correction).** An extended N VII emitter at the 2019 flux is excluded at ~3σ: outside the dip absorber it would have given ΔC ≈ 11 in the dips alone. Either the emitter is covered by the dip absorber, or N VII faded.
- **Geometry not distinguishable:** abs and unabs fits differ by |ΔC| < 1.4 for every line.
- **Single-interval hints, none significant.** Persistent: N VII at rest +35 [13, 65] (ΔC 8.4), O VIII (ΔC 4.5), O VII r in absorption at the boundary (ΔC 6). Shallow: O VII f +20 [5, 41] (ΔC 5). Dips: O VII i at rest (ΔC ≈ 4). A shared flux fits P, S and D for every line (lowest p 0.03 of 140 combinations).
- **Blind scans: nothing significant.** 1 050 noise-only simulations, each fake (all six spectra) scanned in every subset. Best peaks, global p: P 10.22 Å abs ΔC 14.8, 0.07; S 7.74 Å em 15.1 (edge), 0.07; D 19.60 Å abs 10.8 (edge), 0.46; PS 25.86 Å em 15.3 (edge), 0.07 (matches the 10 000-sim 0.063); PSD_abs 19.62 Å abs 14.0, 0.12; PSD_unabs 19.60 Å abs 16.1 (edge), 0.03 (~0.2 after the seven subsets).
- **Next:** split 2019 into dip and non-dip states (needs 2019 pn light-curve intervals); O VII triplet with free velocity and width plus order 2; Phase D photoionisation of both epochs.

## O VII triplet with the velocity free: the change is 2.4–2.7σ, not 3.7σ (2026-12-07)
`scripts/spex_cli/o7_triplet_check.py` (modes coverage, vscan, lrtest) → `products/2019_joint/rgs/spex/joint_O1201_O1701/fast/o7_triplet_check.json`. Frozen continua (the fast setups of both years; shape freedom moves 2020 line fluxes by < 4 mÅ). It reproduces the table above at +450 km/s: 2020 i −9.8 [−17.2, +4.5], 2019 +28.3, z 3.7.

**Coverage.** Only RGS1 sees O VII; RGS2 CCD 4 is dead. In 2020 RGS1 has a dead column at **21.78–21.83 Å**, on O VII i: 21.800 Å at rest, 21.833 Å at +450 km/s. In 2019, 0831791201 has one at 21.79–21.82 Å; 0831791701 has none. Counts per 10⁻⁵ ph cm⁻² s⁻¹ (FWHM 100 km/s):

| | i at −600 | at 0 | at +450 | at +900 | r | f |
|---|---|---|---|---|---|---|
| 2020 RGS1 Persistent + Shallow | 7.2 | 4.9 | 5.8 | 7.5 | 8.7 | 7.9 |
| 2019 RGS1 0831791201 + 0831791701 | 20.7 | 18.7 | 19.3 | 20.6 | 22.1 | 20.2 |

So in 2020 the column removes up to ~35% of the i line's counts (at rest; ~25% at +450 km/s), and the sensitivity changes with velocity.

**The 2020 i flux depends on the assumed velocity.** r and f are free; FWHM 100 km/s; 90% intervals:

| v (km/s) | i at (Å) | 2020 i | 2019 i | z |
|---|---|---|---|---|
| −600 | 21.756 | +7.7 [−3.4, +22.3] | +18.3 [+10.9, +27.0] | 1.1 |
| 0 | 21.800 | +7.9 [−9.7, +32.3] | +28.9 [+19.7, +39.5] | 1.3 |
| +150 | 21.811 | −1.1 [−18.4, +23.0] | +30.2 [+20.9, +40.8] | 2.0 |
| +300 | 21.822 | −8.6 [−20.0, +10.9] | +29.7 [+20.6, +40.2] | 2.9 |
| +450 | 21.833 | −9.8 [−17.2, +4.5] | +28.3 [+19.5, +38.3] | 3.7 |
| +600 | 21.844 | −9.8 [−15.9, +1.7] | +26.6 [+18.2, +36.2] | 4.2 |
| +900 | 21.865 | −10.9 [−17.7, −0.4] | +23.7 [+15.9, +32.7] | 4.4 |

Over 0.05 Å, less than one RGS resolution element, the 2020 flux goes from +8 to −10. The swing happens as the line crosses the dead column; redward of it the 2020 spectrum stays low. The 2019 data alone fix the triplet velocity only to **+100 … +600 km/s** (90%; best +300). Buisson et al. give +450 (−1250, +1700). The +450 km/s used above sits in the steep part of this curve.

**Likelihood-ratio test, velocity profiled.** Joint data vector [2020 P+S, 2019 joint]. r and f free in each year. H1: i free in each year; H0: one i flux for both years. ΔC = C(H0) − C(H1), each minimised over velocity (−1500 … +1500 km/s, 50 km/s steps); p from χ²(1).

| FWHM | velocity | H1 best | ΔC | p | σ (2-sided) |
|---|---|---|---|---|---|
| 100 | common to both years | +350 (i₂₀₂₀ −9.4, i₂₀₁₉ +29.4) | 5.92 | 0.015 | 2.4 |
| 1000 | common | +450 | 7.50 | 0.006 | 2.7 |
| 100 | separate per year | 2020 +800, 2019 +300 | 3.06 | 0.080 | 1.7 |
| 1000 | separate | 2020 +800, 2019 +400 | 4.34 | 0.037 | 2.1 |

**Superseded 2026-12-08: with the corrected transmission the LR test gives 1.7–1.9σ (common velocity) and 1.1–1.2σ (separate); see Correction.** **Conclusion.** The O VII i line seen in 2019 is not detected in 2020, and the 2019 flux is disfavoured at **2.4–2.7σ** if the emitter keeps its velocity, or 1.7–2.1σ if not. That makes it a hint, not a result. The 3.7σ quoted above came from fixing the velocity at +450 km/s, which also places the 2020 line on the edge of an RGS1 dead column.

Not included: the RGS wavelength-scale uncertainty (~5–10 mÅ, i.e. 70–140 km/s, between epochs), which would widen the velocity range further, and order 2, which does not help (see the next section): it stops at ~19 Å (`phase_a/a3/rgs*_o2_mask.csv`), so it covers O VIII and Ne/Mg but not O VII or N VII.

## RGS order 2: what it adds below 19 Å (2026-12-07)

Orders 1 + 2 fitted jointly, with a free norm per spectrum and the continuum frozen as for order 1.
- **2019:** `rgs_2019_check.py --orders 12`, workspace `joint_O1201_O1701_o12`.
- **2020:** `rgs_joint_fit.py --orders 12 --dumps`, workspace `joint_Persistent_Shallow_o12`, Persistent + Shallow.
- **Line comparison:** `rgs_order2_lines.py`, output in `products/2019_joint/rgs/spex/order2_lines.json`.
- **Checks:**
  - With order 1 alone, the modified scripts reproduce the old batch, mask and dumps exactly.
  - The fast scan matches SPEX: worst |ΔC| difference 0.02 in 2019, identical baseline C in 2020.
- **Global p (2019):** 6 000 noise-only simulations of the order 1 + 2 data, using the same blind scan. Their maximum ΔC (any width or sign) has percentiles 10.4 / 14.2 / 19.3 (50 / 90 / 99%).

Fluxes are in 10⁻⁶ ph cm⁻² s⁻¹ with 90% intervals.

**2019, 13.53 Å emission.** This is the only line that changes substantially. The feature becomes much stronger: local ΔC goes from about 12 (order 1) to 23–24 (orders 1 + 2).

| FWHM (km/s) | peak | ΔC | p (same width and sign) | p (whole search) |
|---|---|---|---|---|
| 100 | 13.54 Å | 23.4 | 5×10⁻⁴ (3.3σ) | 1.7×10⁻³ (2.9σ) |
| 1000 | 13.54 Å | 24.4 | 3×10⁻⁴ (3.4σ) | 7×10⁻⁴ (3.2σ) |
| 3000 | 13.54 Å | 24.2 | 3×10⁻⁴ (3.4σ) | 8×10⁻⁴ (3.1σ) |

- **Where the signal comes from:** mostly RGS2 order 1 in O1201 (ΔC 14), RGS1 order 2 in O1201 (8) and RGS2 order 2 in O1701 (8–10).
- **Consistency across spectra:** the per-spectrum fluxes are consistent with one line (χ² ≈ 10 for 7 dof).
- **Identification is ambiguous:**
  - Ne IX i (13.553 Å) at −450 km/s. The Ne IX triplet with a free common velocity gives ΔC 26.4 at −450 km/s, with r / i / f = +1.1 / +5.9 / +2.0.
  - Fe XIX 13.525 Å at about +150 km/s.
  - The O VII lines are at +300 km/s, which favours neither.
- **Comparison:** the 2019 N VII and O VII i lines are much stronger: p < 2×10⁻⁴ for every simulated width, with ΔC 42–56.

**2019, other lines.**
- O VIII Lyα: ΔC 11.8–13.6, flux 6.1 [3.0, 9.6] at rest, FWHM 100. Global p 0.04 at its own width, 0.13–0.31 across the whole search, so a hint.
- Mg XII: ΔC 10.
- Fe XVII 15.01 Å absorption: ΔC 7.

**2020.**
- Fe XVII 17.05 Å absorption strengthens from ΔC 4.7 (order 1) to 8.2–9.1, with flux −13 [−18.6, −6.0]. Fe XVII 15.01 Å stays at −5.3 [−10.6, +0.6], so the 17.05/15.01 ratio is still inconsistent with Fe XVII (same as the earlier Fe XVII test).
- Two order-1 hints vanish with order 2, so treat them as order-1 artefacts:
  - Ne IX f absorption: ΔC 6–8 → 0.8.
  - Mg XII: ΔC 5.4 → 3.0.
- O VIII 5.7 [−1.3, +13.6] agrees with 2019 (6.1 [3.0, 9.6]).
- Ne IX i is −1.9 [−8.6, +5.6] in 2020 against +6.6 [4.0, 9.4] in 2019, a difference of z ≈ 1.8.
- Blind-scan peaks below 19.3 Å are at 8.36 Å (emission, ΔC 9.7) and 17.06 Å (absorption, 8.9). Both are below the median order-1 noise maximum (about 10).

**Calibration notes.**
- 2019: the O1701/O1201 norm ratio is 1.70 in order 1 but 1.33 in order 2. One shared model doesn't fit both wavebands exactly; the free norm per spectrum absorbs this.
- 2020: the RGS2 order-2 Persistent norm is 0.86, also absorbed by its free norm.

**Conclusion.** Order 2 adds one candidate in 2019 at 13.53 Å, about 3σ after the look-elsewhere correction, either Ne IX i or Fe XIX. It also removes two 2020 order-1 artefacts. It changes nothing about O VII or N VII, which order 2 does not cover.

## pn Fe K in the dips (Dipping_HighFlux + Dipping_LowFlux) (2026-12-07)

`xspec_cli/pn_fek_dips.py`, output in `products/0865600201/pn/xspec/fek_dips/<variant>/`. This uses the v2 machinery: numpy W-stat, the continuum refitted in every fit and every fake, and instrumental-line nuisance terms.
- **Band:** 2–10 keV.
- **Model, per interval:** TBabs(Galactic) × TBpcf(N_H, f = 1) × (bbodyrad + powerlaw + line). N_H, kT, bb norm, Γ and pow norm are free per interval. The line has one photon flux for both intervals.
- **EW:** relative to the exposure-weighted absorbed continuum.

**Covering fraction fixed at 1.**
- Above 2 keV a free covering fraction runs to its limit: 0.99997 for HighFlux and 0.993 for LowFlux. Partial covering only matters for the soft flux that leaks through below 2 keV.
- At the limit, the covering-fraction derivative is wrong, because XSPEC refuses the +step. The N_H–f degeneracy then sends the linearised continuum to unphysical values (f = 6.5, Γ = −7), and the line ΔW no longer matches XSPEC.
- With f fixed at 1 (`--pcf` frees it), the fast fits match full non-linear XSPEC fits:
  - The baseline W is identical: 116.72.
  - Line norms agree within 2%, and ΔW within 0.03 (own background). Example: 6.70 keV, 2.78 vs 2.76.

**Fitting note.** The LowFlux fit has two continuum solutions:
- a cool blackbody (0.22 keV) plus a Γ ≈ 1.9 power law, found with the own and pooled backgrounds;
- a hot blackbody (1.4 keV) with a negligible power law, found with the eclipse background and the 3 keV start.

In the second solution the power-law parameters are unconstrained. The fit statistic and line ΔW are unaffected, but the EW now uses the XSPEC best-fit continuum, not the linearised one.

**Results.** Nothing is significant.

| background | blind max ΔW, absorption | p (whole search) | targeted Fe XXV + XXVI ΔW | p | Fe XXV EW at rest (90%) | Fe XXVI EW at rest (90%) |
|---|---|---|---|---|---|---|
| own | 3.6 (6.70 keV, σ 0.1) | 0.58 | 3.8 | 0.22 | −19.5 [−39.0, −0.3] | −11.5 [−33.5, +10.1] |
| eclipse | 6.9 (6.70 keV, σ 0.1) | 0.14 | 6.9 | 0.049 | −28.5 [−48.5, −8.7] | −11.0 [−33.5, +11.2] |
| pooled | 6.3 (6.75 keV, σ 0.1) | 0.18 | 7.0 | 0.049 | −25.9 [−43.5, −8.0] | −12.7 [−32.2, +7.2] |

- **Simulations:** 10 000 per background choice.
- **Strongest peak overall:** with the own background it is emission at 6.25 keV (ΔW 3.8, p = 0.52).
- **Systematics, own background:**
  - Without the nuisance lines: Fe XXV −15.4 [−34.1, +3.0], Fe XXVI −7.0 [−27.5, +13.3].
  - Band starting at 3 keV: Fe XXV −17.7 [−39.0, +3.7], Fe XXVI −2.5 [−25.3, +19.9].

**Comparison with NICER** (Asai et al. 2024: Fe XXVI −17 ± 5 eV, Fe XXV < 3 eV):
- **Fe XXVI:** the dips allow NICER's value: −11.5 [−33.5, +10.1] eV. The dip data are about twice as uncertain as the Persistent + Shallow limits, so they neither confirm nor exclude it.
- **Fe XXV:** a weak hint of absorption in the dips, with best EWs of −20 to −29 eV. Zero is excluded at 90% with every background choice, but not without the nuisance lines or with the 3 keV band. Its significance is low:
  - p = 0.14–0.58 for the whole search;
  - p = 0.05 for the targeted pair, eclipse and pooled backgrounds only.
  
  If real, it would disagree with NICER's Fe XXV < 3 eV. But NICER averages a whole month, whereas this measures the dips alone.

**Conclusion.** No Fe XXV or XXVI absorption is detected in the dips. The earlier Persistent + Shallow result therefore doesn't come from excluding the dips; the dips just don't constrain NICER's Fe XXVI line.

## Correction (2026-12-08): absorber transmission was wrong, so every absorber-corrected photon flux was too low

**The bug.** A SPEX `plot adum` dump of a *model* (`plot type model`) writes the flux column as **log₁₀**(ph m⁻² s⁻¹ keV⁻¹), whatever `plot ux` and `plot uy` say. SPEX silently ignores `plot uy pa`. This was tested with a power law of known flux: the column is 3.917 at 12.33 Å, against an expected log₁₀ 3.92 per keV. Data and count dumps are linear; they were validated against SPEX C before.
- `fast_line_scan.Setup` built the absorber transmission T(E) as `abs/unabs` of these dumps, which is a ratio of logarithms. It should be `10**(abs − unabs)`. That is now fixed.
- The old T was too high, so the line templates had too many counts per unit flux and every absorber-corrected flux came out too low. The "negative absorbed flux at O I 23.5 Å" noted in Phase C2 was simply a negative log value.

**Independent check against SPEX.** The fast-code amplitude was compared with the SPEX scan's own fitted Gaussian norm at 10 wavelengths, 8.4–24.8 Å (2020 P+S, FWHM 100 km/s).
- With the corrected T the ratio is constant to ±1% (max/min 1.02): 49.5 m⁻² per 10⁴⁴ ph s⁻¹, which is 1/(4πd²) at 13.0 kpc.
- With the old T the ratio drifted by a factor of 4.1 from Mg XII down to N VII.
- The earlier validation compared only ΔC, which does not depend on the template normalisation, so it could not catch this.

**Transmission at the lines (new / old):**

| | N VII | O VII i | O VIII | Ne X |
|---|---|---|---|---|
| 2019 (joint, o1) | 0.25 / 0.58 | 0.24 / 0.50 | 0.39 / 0.62 | 0.70 / 0.81 |
| 2020 Persistent + Shallow | 0.14 / 0.61 | 0.13 / 0.58 | 0.25 / 0.71 | 0.60 / 0.88 |

**Unchanged:** every ΔC, local significance, simulation and global p-value. Also unchanged are all EWs and EW limits (C5, shape-freedom limits, the Fe XVII test and the targeted windows), because the EW is measured against the same absorbed continuum. All of these were rerun and agree to the printed digit. The detections and non-detections stand.

**Changed:** every absorber-corrected photon flux, by T_old/T_new (×1.0–4.6; ×8.8 for the dips with the dip absorber). Rerun 2026-12-08: `line_upper_limits.py`, `rgs_shape_freedom.py limits`, `rgs_2019_comparison.py`, `rgs_2019_check.py lines` (o1, o12), `rgs_intervals_2020.py lines`, `o7_triplet_check.py`, `rgs_order2_lines.py`, `fe17_absorption_test.py`, `rgs_targeted_windows.py data/significance`. Fluxes below are in 10⁻⁶ ph cm⁻² s⁻¹, 90%.

**C5 limits.** The 90% emission flux limits are **0.8–15 ×10⁻⁵** ph cm⁻² s⁻¹, not 0.6–3.3 ×10⁻⁵. Examples: Mg XI 0.77, Ne IX 1.0, Ne X 1.7, O VIII 3.7, Mg XII 3.7, O VII r 2.6, N VII 10.8, O VII f 12.9, O VII i 14.3 ×10⁻⁵.

**Buisson et al. (2020) quote observed fluxes, not absorber-corrected ones.**
- Their lines are Gaussians on a local power law over ±2 Å, with no absorber in the model (§3.2 of arXiv:2007.14407).
- Our 2019 fluxes × T agree with theirs: N VII 36.4 × 0.25 = 9.2 (theirs 9 −4/+5), O VII r+i+f 65.8 × 0.24 = 15.9 (13 −8/+9), O VIII 8.4 × 0.39 = 3.2 (8 −7/+10).
- So the 2026-11-24 table "2020 flux vs 2019" compared an absorber-corrected 2020 flux with an observed 2019 flux. Even with the right T it would not be like for like. **The valid comparison is our own 2019 pipeline against 2020**, both corrected with their own absorber:

| line (2019 velocity, FWHM 100) | 2019, this pipeline | 2020 P+S | consistent? |
|---|---|---|---|
| N VII Lyα (+650) | 36.4 [25.0, 49.5] | 49.7 [8.0, 101.4] | yes |
| O VIII Lyα (+400) | 8.4 [3.7, 13.7] | 16.0 [−3.3, 38.1] | yes |
| O VII r (+450) | 16.6 [5.0, 30.8] | −10.4 [−49.8, 42.1] | yes |
| O VII i (+450) | 62.0 [43.4, 83.2] | −43.0 [−77.8, 23.2] | see below |
| O VII f (+450) | 3.7 [−7.1, 17.9] | 63.7 [5.5, 137.0] | 1.4σ |
| O VII r+i+f | 65.8 [43.8, 90.1] | 22.6 [−62.3, 122.6] | yes |

**O VII i change: 1.7–1.9σ, not 2.4–2.7σ.**
- In 2020 T ≈ 0.13 at O VII, so the 2020 limit in intrinsic units is about 2× weaker relative to 2019 than before.
- `o7_triplet_check.py`, velocity profiled:
  - common velocity: ΔC **3.05** (FWHM 100), p 0.081 (1.7σ); ΔC **3.51** (1000), p 0.061 (1.9σ);
  - separate velocities: ΔC 1.30 / 1.52, p 0.25 / 0.22 (1.1 / 1.2σ).
- At a fixed +450 km/s z is 2.5, not 3.7 (+600: 3.0; +900: 3.3; ≤ 1.0 at −900 … +150).
- **The O VII triplet change is no longer even a strong hint.**

**Dips: the extended N VII emitter is no longer excluded.**
- In the unabsorbed-line variant (T of P/S, now 0.14 at N VII) the dip flux is −8.1 [−33.8, +35.3], not −2 [−8, 8].
- The 2019 flux (36) sits at the 90% edge: ΔC ≈ 2.8, about 1.7σ, not ~3σ.
- A shared flux fits P, S and D for every line (lowest p 0.03).
- Persistent N VII at rest: +154 [55, 285] (ΔC 8.4).

**Order 2.**
- 2019 13.53 Å: Ne IX i 8.0 [4.9, 11.5] / Fe XIX 8.3 [5.2, 11.7] (o12, at rest).
- 2020 Ne IX i −3.2 [−14.4, 9.3], so z ≈ 1.5 (was 1.8).
- O VIII o12: 9.9 [4.8, 15.5] (2019) vs 15.9 [−3.7, 38.2] (2020).
- 2020 Fe XVII 17.05 Å: −29.6 [−42.4, −13.7] (o12).
- Mg XII: 4.1 [1.9, 6.5] (2019 o12) vs 11.9 [0.6, 23.9] (2020 o12).

**Phase D (pion).** The same bug made every pion grid a log ratio (emission relative to the SED, independent of L). All pion results were redone; see `phase_d_results.md`.

**Revised conclusions.**
1. The 2019 lines are recovered blind (unchanged).
2. 2020 is consistent with the 2019 intrinsic N VII, O VIII and O VII fluxes. It is not sensitive enough to detect them: in intrinsic units the 2020 90% intervals are 2.5–4× wider than the 2019 ones.
3. The O VII i/f change and the dip argument against an extended N VII emitter both drop below 2σ.
4. No line is detected in 2020 (unchanged).

## Still to do in B1–B5
- 1σ errors (`error dchi 1`) for the B1 results table (Caruso quotes 1σ).
- ~~Switch pn SPEX fits to W-stat~~ done: workflow default is wstat for pn and cstat for RGS (`--fit-stat` overrides). Existing pn SPEX C values (B1: 68.6) were C-stat; the B1 W-stat is 55.3.
- ~~Phase C setup and RGS blind scan~~ done: no significant line (above). C5 limits done (above). Fe XVII test done (none); pn Fe K v2 done: per-interval continuum + instrumental-line nuisance terms, 10⁴ sims, no Fe XXV/XXVI absorption (|EW| < 23 / 26 eV, 90%). ~~Continuum-shape freedom in the RGS fits; targeted windows; 2019 and NICER comparisons~~ done 2026-11-24 (above). Simulations finished (10 008 free-shape, 6 000 targeted); progress page refreshed. ~~Fe K search on the pn dip intervals; the 2019 observations through the same pipeline~~ done (above). RGS order 2 done 2026-12-07 (above). Phase D started 2026-12-07: see `docs/phase_d_results.md`. The 2019 split should be flare / quiet, not dip / non-dip (2019 has no dips).
- ~~pn/RGS N_H offset~~ explained: Shallow has slightly more soft absorption than Persistent (RGS rate ratio 0.96–0.98 vs pn 1.03).
- Alternative continuum `dbb + comt` (ΔC comparison).
