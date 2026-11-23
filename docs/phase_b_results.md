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

## Still to do in B1–B3
- 1σ errors (`error dchi 1`) for the results table (Caruso quotes 1σ).
- RGS Persistent: needs the smoothed background (`rgs*_bkgsm_*`) in the SPEX conversion (`port_to_spex.py` currently uses the raw BGSPEC) and the A3 masks as `ign` ranges.
- XSPEC cross-check of the pn Persistent fit (B3: parameters agree within errors).
- Alternative continuum `dbb + comt` (ΔC comparison); other intervals; joint pn+RGS (B4); dips (B5).
