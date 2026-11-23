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

## Still to do in B1–B3
- 1σ errors (`error dchi 1`) for the results table (Caruso quotes 1σ).
- Residual check of the pn-frozen RGS fit for a broad soft-band trend (see "Adopted strategy").
- XSPEC cross-check of the pn Persistent fit (B3: parameters agree within errors).
- Alternative continuum `dbb + comt` (ΔC comparison); other intervals; joint pn+RGS (B4); dips (B5).
