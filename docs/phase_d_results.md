# Phase D results: photoionisation modelling

*Started 2026-12-07. Companion to `docs/line_search_plan.md` §5. 2019 = 0831791201 + 0831791701 (flaring state);
2020 = 0865600201 (Persistent + Shallow). Figures: `scripts/plots/make_phase_d_figures.py` →
`products/2019_joint/phase_d/figures/`.*

**Revised 2026-12-08.** Every `pion` result written before this date was wrong. A SPEX `plot adum` dump of a model
writes the flux as **log₁₀**(ph m⁻² s⁻¹ keV⁻¹), so each grid "spectrum" was a log ratio that did not scale with the
luminosity. The same bug made the line transmission too high in Phases B/C (see `phase_b_results.md`, Correction
2026-12-08). The grids were rebuilt from the cached SPEX runs and all the fits redone. The numbers below are the
corrected ones.

## Summary (2026-12-08)

- **2019 has photoionised line emission; 2020 shows none.** In a SPEX `pion` emission fit (lines only, RGS orders
  1 + 2), 2019 gives ΔC = 81.8. In 2020 the best anywhere on the grid is ΔC = 7.0, below the median noise maximum
  of the line scans (~10).
- **The 2019 gas** (pn + NuSTAR SED):
  - log ξ = 1.2 (1.1–1.3);
  - N_H ≈ 10²² cm⁻²;
  - n = 10¹³–10¹⁵ cm⁻³ (best 10¹⁴), bounded on both sides;
  - velocity +400 (+300 to +600) km/s.
  - The ionisation agrees with Buisson et al. (2020), who found log ξ 1.35 ± 0.2.
- **Location.** We follow Buisson et al. and assume the gas sees the intrinsic, unobscured source. Our strictly
  simultaneous pn + NuSTAR fit gives 1.5×10³⁸ erg/s for it, compared with their assumed 2×10³⁸. Then
  r = √(L/nξ) = **10¹¹–10¹² cm, best 3×10¹¹ cm, about the binary separation**. That is 10–100× tighter than their
  r ≲ 10¹³ cm, because the density lower limit is about 100× higher. It assumes no strong UV field (D2.6).
- **Geometry.** The emitting layer is thin: Δr = N_H/n ≈ 10⁸ cm, so Δr/r ~ 10⁻³. Its covering is small:
  Ω/4π ≈ 3×10⁻⁴ at N_H = 10²². That points to a thin skin or clumps (a disc atmosphere or part of the wind), not
  a shell.
- **2020.** The same gas lit by the fainter 2020 source would make lines about 10× weaker than in 2019 (ΔC ≈ 0).
  The 2020 data only exclude 20–45 times more gas. So 2020 does not tell us whether the gas left.
- **Caveat.** At solar abundances the single-zone model under-predicts N VII by about 7× (D2.6). With N at 10×
  solar it matches N VII, O VII r and O VIII (ΔC 100.7, +18.9 over solar; ξ, N_H and n unchanged), but still
  under-predicts O VII i by 3×.
- **2020 Shallow hint** (ΔC 12.2, low-density gas): p = 0.012 for Shallow alone, **p = 0.050 (1.6σ)** over the
  search as run (all phases). Not significant.

## D2.1 The method

- **Grids:** `scripts/spex_cli/pion_emission_grid.py`.
  - The model is `pion` in emission only (fcov 0, omeg 1, v_rms 100 km/s).
  - It is ionised by the SED from an XSPEC continuum: bbodyrad + powerlaw, with the power law × exp(−0.1 keV/E)
    × exp(−E/100 keV), at 13 kpc.
  - The SPEX energy grid must span 10⁻⁴–10³ keV (`egrid log 1e-4:1e3 200000 kev`). A narrow grid gives an
    ionisation balance about 10× off.
  - All multiplicative components of one additive component must be on one `com rel` line: a second `com rel`
    replaces the first.
  - **Model dumps are log₁₀ per keV** (tested 2026-12-08 with a power law of known flux; `plot uy` is ignored).
    `run_one` converts them to linear ph m⁻² s⁻¹ Å⁻¹ before subtracting the SED-only spectrum.
  - Check: emission at fixed ξ now scales with L. The O VIII band ratio between the NuSTAR and pn-only grids is
    22, against a luminosity ratio of 25.
- **Fits:** `scripts/spex_cli/pion_emission_fit.py fit ... --lines-only`.
  - Each grid spectrum is shifted on a velocity grid (−1500 to +1500 km/s, step 100).
  - It is folded through the RGS responses × the absorber transmission (`fast_line_scan.Setup.fold`).
  - Its amplitude (omeg) is fitted with C-stat, emission only.
  - The folded flux scale matches SPEX's own fitted Gaussian norms to ±1% over 8–25 Å.
  - **Lines only:** a 0.6 Å running median is subtracted from each template first. In 2020 the full template
    gave ΔC 21.7, of which 24.6 came from its smooth part and only 5.5 from the lines: it was fitting continuum
    residuals.
- **Ionising luminosity:** `pion_emission_fit.py lion` computes L(13.6 eV–13.6 keV) from the SED parameters.
  - SPEX `par show` ignores the multiplicative `etau` cut-offs and overstates L by 18% (2020) to 42% (2019 pn M2).
  - `lion` agrees with XSPEC to 0.2%.
- **What the amplitude measures.** At fixed ξ, the line flux ∝ omeg × N_H × L/ξ, and the emission measure
  n²V = omeg 4π N_H L/ξ does not depend on n. Two consequences:
  - only the product omeg × N_H is set by the line flux;
  - N_H and n are set by line ratios (optical depth, stratification, the O VII f/i ratio).

## D2.2 2019: the lines

The SED is the strictly simultaneous pn + NuSTAR M2 (D2.4), L_ion = 1.49×10³⁸ erg/s. Two grids were used:
- wide (`pion_2019_nuM2`): log ξ 1.0–2.5 in steps of 0.25; N_H 10²¹, 10²², 10²³, 3×10²³, 10²⁴; n 10¹⁰–10¹⁴;
- zoomed (`pion_2019_nuM2_zoom`): log ξ 1.0–1.5 in steps of 0.1; N_H 3×10²¹, 10²², 3×10²²; n 10¹³–10¹⁶.

ΔC is the improvement over the continuum alone, maximised over the other parameters (the best of the two grids
at each value).

| log ξ | 1.0 | 1.1 | **1.2** | 1.3 | 1.4 | 1.5 | 1.75 | 2.0 | 2.5 |
|---|---|---|---|---|---|---|---|---|---|
| ΔC | 76.3 | 80.4 | **81.8** | 79.2 | 75.8 | 68.3 | 49.3 | 37.1 | 25.6 |

| N_H (cm⁻²) | 10²¹ | 3×10²¹ | **10²²** | 3×10²² | 10²³ | 3×10²³ | 10²⁴ |
|---|---|---|---|---|---|---|---|
| ΔC | 56.9 | 73.3 | **81.8** | 79.2 | 61.8 | 43.1 | 31.5 |

| n (cm⁻³) | 10¹⁰ | 10¹¹ | 10¹² | 10¹³ | **10¹⁴** | 10¹⁵ | 10¹⁶ |
|---|---|---|---|---|---|---|---|
| ΔC | 42.4 | 55.3 | 72.5 | 81.2 | **81.8** | 80.4 | 73.4 |

**What drives the density** (`density_driver.py`, a scratch script). This is ΔC below the best at fixed log ξ,
N_H = 10²² and v = +400, with wavelength windows removed from the data:

| data used | n = 10¹⁰ | 10¹¹ | 10¹² | 10¹³ | 10¹⁴ | 10¹⁵ | 10¹⁶ |
|---|---|---|---|---|---|---|---|
| all | 39.4 | 25.9 | 8.5 | 0.3 | 0 | 1.4 | 8.6 |
| without 13.3–13.9 Å (Ne IX / Fe XIX) | 29.1 | 16.3 | 2.5 | 0 | 1.5 | 4.1 | 11.8 |
| without 21.4–22.3 Å (O VII) | 10.9 | 10.4 | 7.7 | 2.1 | 0 | 0.1 | 0 |
| without both | 0.9 | 0.9 | 0.6 | 0 | 0 | 0.2 | 0.4 |

(n ≤ 10¹⁴ from the wide grid at log ξ 1.25; n ≥ 10¹³ from the zoomed grid at 1.2.)

- **O VII alone** gives n ≳ 10¹² and the upper bound: at ≥ 10¹⁶ the i line itself weakens.
- **The 13.53 Å feature** (Ne IX i or Fe XIX, ~3σ, found with order 2) pushes the lower bound from 10¹² to 10¹³.
  Ne IX has a critical density about 20× higher than O VII, so it probes where O VII has saturated.
- **Without the 13.53 Å feature:** n ≳ 10¹², and r ≲ 3×10¹² cm.
- **What `pion` puts at 13.53 Å:** all of it is Ne IX i. Fe XIX is absent at log ξ 1.2.
  - The model's Ne IX i is about 4, against 8.0 [4.9, 11.5] measured (×10⁻⁶).
  - At the common +400 km/s it sits at 13.57 Å, against the observed peak at 13.54 Å.
  - If the feature is Fe XIX, it needs a second, hotter zone (log ξ ≳ 2.5), and the density bound is n ≳ 10¹².
  - Model Ne IX f/i is 0.23 at 10¹³ and 0.02 at 10¹⁴; the 2019 triplet fit gives about 0.35 (wide errors).

- **Velocity:** +400 km/s. It is within ΔC 1.2 of the best for +300 to +600; 0 km/s is disfavoured by 3.8.
- **Amplitude:** omeg = 3.2×10⁻⁴ at N_H = 10²², so omeg × N_H ≈ 3×10¹⁸ cm⁻².
- **SED shape barely matters:**
  - With the pn-only SED (L 5.9×10³⁶) the fit gives the same log ξ (1.25), N_H (10²²) and n (10¹⁴), with
    ΔC 79.9.
  - omeg is 7.0×10⁻³: 22× larger, as the luminosity ratio requires.
- **Full template** (the continuum part of `pion` kept; coarse pn-only grid): log ξ 1.25, ΔC 73.3, against 78.5
  for lines only on the same grid.
- **Predicted vs measured line fluxes** (10⁻⁶ ph cm⁻² s⁻¹, intrinsic). Measured means Gaussians at the 2019
  velocity, from `rgs_2019_check.py lines`.

| | N VII | O VII r | O VII i | O VIII | Ne IX i |
|---|---|---|---|---|---|
| `pion` best fit | 4.6 | 22.7 | 29.0 | 13.9 | 4.0 |
| Gaussian fits | 36.4 [25.0, 49.5] | 16.6 [5.0, 30.8] | 62.0 [43.4, 83.2] | 8.4 [3.7, 13.7] | 8.0 [4.9, 11.5] (o12) |

The single-zone model is a compromise (D2.6).

## D2.3 2020: no photoionised emission, and the same-gas test

- **Lines-only fit to 2020** (2020 SED, L_ion = 1.09×10³⁶ erg/s): the best is ΔC 7.0, at log ξ 0.75, n 10¹⁰
  (O VII f dominant). The full template gives 7.8. Both are below the median noise maximum of the line scans
  (~10). No detection.
- **Per phase** (`pion_emission_fit.py fit ... 2020P_o12 | 2020S_o12 | 2020D_abs | 2020D_unabs --lines-only`,
  same 2020 grid; Dipping is order 1 only):

| 2020 phase | best ΔC | best fit |
|---|---|---|
| Persistent | 6.8 | log ξ 2.5, −1500 km/s (grid edges): noise |
| **Shallow** | **12.2** | log ξ 0.75, n 10¹⁰, N_H 10²³, +700 km/s; O VII f dominant (132×10⁻⁶ intrinsic) |
| Dipping, line behind the dip absorber | 5.7 | −1500 km/s (edge): noise |
| Dipping, line outside it | 5.7 | −1500 km/s (edge): noise |
| Persistent + Shallow | 7.0 | log ξ 0.75, n 10¹⁰ |

  - The Shallow hint is the Phase C O VII f excess (Shallow: +97 [22, 194] ×10⁻⁶ at +450 km/s, ΔC 5.1), now
    fitted as low-density gas. That would be a different gas from 2019's: n 10¹⁰ instead of ≳ 10¹³, at
    r = √(L/nξ) ≈ 4×10¹² cm.
  - **It is not significant** (`pion_phase_sims.py`, 1 798 noise-only fakes, 2026-12-08). Each fake is a Poisson
    draw from the frozen-continuum baseline, with each spectrum's continuum scale refitted, then searched exactly
    as the data were: the same lines-only grid (ξ, N_H, n), v −1500 to +1500 km/s, omeg ≥ 0, in P, S, P + S and
    the two Dipping cases. The observed values are reproduced (S 12.16).

| subset | observed max ΔC | noise 50 / 90 / 99% |
|---|---|---|
| Persistent | 6.8 | 3.7 / 7.9 / 12.4 |
| **Shallow** | **12.2** | 3.7 / 8.1 / 12.3 |
| Persistent + Shallow | 7.0 | 3.9 / 7.8 / 13.0 |
| Dipping, behind absorber | 5.7 | 3.7 / 7.7 / 13.2 |
| Dipping, outside | 5.7 | 3.6 / 7.5 / 13.3 |
| any of the five | 12.2 | 6.3 / 10.5 / 15.1 |

- Shallow alone: p = 0.012 (20/1798), 2.3σ.
- Over all phases (the search as run): **p = 0.050 (88/1798), 1.6σ.**
- The low-density Shallow gas is therefore not claimed. Output: `products/0865600201/phase_d/pion_2020/phase_sims/`.
- **Same-gas test:** keep n, N_H, r, velocity and covering at the 2019 values. Then ξ ∝ L, so
  log ξ(2020) = 1.25 + log(1.09/5.88) = 0.52.
  - This uses pn-only luminosities in both years. The coarse 2019 grid is the one whose n and N_H values also
    exist in the 2020 grid.
  - The `pion` 2020 template at that ξ, with the 2019 covering, is folded through the 2020 responses.

| log ξ (2020) | predicted ΔC vs no gas | 3σ upper limit on the amount | predicted O VII i |
|---|---|---|---|
| 0.25 | +0.1 | 63× the 2019 amount | < 0.3 |
| **0.50** | **−0.0** | **45×** | 1.5 |
| 0.75 | −0.3 | 20× | 4.5 |

Predicted fluxes are in 10⁻⁶ ph cm⁻² s⁻¹; 2019 measured O VII i is 62.

- **The 2019 gas would be invisible in 2020.** At the lower ξ the recombination lines are weak, and 2020 is less
  sensitive (T ≈ 0.13 at O VII). So the 2020 non-detection does not tell us whether the gas left.
- If 2020 was unobscured while 2019 was at 1.5×10³⁸ intrinsically, the luminosity ratio is ~0.007 instead of 0.19.
  The 2020 lines would then be fainter still, so the conclusion holds either way.

## D2.4 The 2019 ionising SED: pn alone, then pn + NuSTAR

**pn alone** (`scripts/xspec_cli/pn_sed_2019.py`, 0.7–10 keV, both observations, shape shared):

| Model | W / dof | L_ion (erg/s) |
|---|---|---|
| M1 one partial absorber | 878.6 / 170 | 3.5×10³⁶ |
| M2 two partial absorbers | 775.3 / 168 | 5.9×10³⁶ |
| M3 absorber + scattered (index tied) | 874.5 / 169 | 2.4×10³⁶ |

With M3's index left free, pn alone ran to an unphysical solution (Γ 6.2, a 0.22 keV black body with norm 4×10⁹,
L ~ 10⁴⁵). Γ is now confined to 1–3.5.

**NuSTAR** (90501309002 with 0831791201, 90501309004 with 0831791701): `scripts/09_nustar_2019.sh`.
- Source 60″, background 90″ at 210″ north. Background is about 1.5% of the source counts.
- The pipeline runs in `~/nustar_work`: NuSTARDAS creates symbolic links, which the exFAT project drive refuses.

**The observations are only half simultaneous.**

| Pair | Shared time | Share of XMM | Share of NuSTAR |
|---|---|---|---|
| 0831791201 / 90501309002 | 20.3 ks | 48% | 50% |
| 0831791701 / 90501309004 | 24.0 ks | 56% | 76% |

- **Full observations:**
  - In pair 1, NuSTAR's time outside the overlap caught flares XMM missed: its 3–10 keV rate in the shared time
    is 0.70× its full mean.
  - The full-observation joint fit gave NuSTAR/pn 1.7, and opposite obs-2/obs-1 ratios (pn 1.56, NuSTAR 0.85).
  - That fit is discarded.
- **Shared time:** the 3–10 keV light curves track each other (log-rate correlation r = 0.94–0.95).
- **Strictly simultaneous spectra:** `scripts/10_simultaneous_2019.sh` with `scripts/simultaneous_gti.py`
  (the GTI intersection) → `spec_simult/`. Both instruments then give obs 2 / obs 1 ≈ 1.22–1.28.

`pn_sed_2019.py --nustar --simult` (pn 0.7–10 keV, NuSTAR 3–79 keV):

| Model | W / dof | L_ion (erg/s) | NuSTAR / pn |
|---|---|---|---|
| M1 | 3350.9 / 925 | 1.3×10³⁶ | 1.29 |
| **M2** | **2254.9 / 923** | **1.5×10³⁸** | 1.33 |
| M3 | 4254.2 / 924 | 6.0×10³⁶ | 1.37 |

M2:
- **Absorbers:** 1.26×10²⁴ cm⁻² covering 95%, and 6.7×10²⁴ cm⁻² covering 97%. Only about 0.15% of the source
  is seen unobscured.
- **Continuum:** black body kT 1.50 keV with a radius of about 10.5 km at 13 kpc, plus a Γ = 2.43 power law.
- **Unabsorbed luminosity:** about 1.5×10³⁸ erg/s, near the Eddington limit for a 1.4 M☉ neutron star.
  Buisson et al. assumed 2×10³⁸ (15 kpc), so the two agree.

**Caveats:**
- NuSTAR/pn is still 1.3.
- `TBpcf` has no Compton scattering, which matters at 7×10²⁴ cm⁻².
- The intrinsic luminosity is extrapolated from a 0.15% leak, so it is an order of magnitude.
- W/dof is 2.4 for a flare-averaged spectrum.

**This is the adopted 2019 SED** (D2.2). It sets the luminosity the gas sees, and so r, but hardly affects ξ.

## D2.5 Location and geometry

**Assumption.** The gas sees the intrinsic, unobscured source, as Buisson et al. assumed. We take L = 1.5×10³⁸
erg/s.

- **Radius:** r = √(L/nξ), with log ξ 1.2 (1.1–1.3) and n 10¹³–10¹⁵:
  - **r ≈ 10¹¹–10¹² cm, best 3×10¹¹ cm** (n 10¹⁴);
  - the 3σ density range, about 10¹²–10¹⁶, widens this to about 3×10¹⁰–3×10¹².
  - If the gas saw only the pn-only luminosity (5.9×10³⁶), r would be 2×10¹⁰–2×10¹¹ cm.
- **Binary:** q = M₂/M_NS = 0.14 and i ≈ 81° (Knight et al. 2022). With P = 76 841 s and M_NS 1.4–2.0 M☉:
  - separation a = 3.2–3.6×10¹¹ cm;
  - neutron-star Roche lobe 0.55 a (Eggleton) = 1.7–2.0×10¹¹ cm.
- **So the gas lies at about the binary scale (0.3–3 a).** It is near or just outside the neutron star's Roche lobe.
- **Thickness:** Δr = N_H/n ≈ 10⁸ cm (10⁷–10⁹), so Δr/r ~ 10⁻³. Covering Ω/4π ≈ 3×10⁻⁴ at N_H 10²² (only the
  product is measured). A thin, dense skin or clumps:
  - for example the irradiated atmosphere of the outer disc or disc rim;
  - or dense clumps in the wind.
  - Buisson et al. suggest "a hot accretion disc atmosphere or a component of the wind".
- **Velocity:** +400 km/s is larger than the Keplerian speed at 3×10¹¹ cm (≈ 250 km/s for 1.4 M☉).
  - Candidate explanations: the red emission half of a P Cygni profile (the wind is seen in the optical,
    Muñoz-Darias et al. 2020, up to ~2400 km/s, and in the UV, Castro Segura et al. 2022), the systemic velocity,
    or the RGS wavelength scale (~70–140 km/s between epochs).
  - Not yet tested.

## D2.6 Caveats (logic check, 2026-12-08)

1. **UV photoexcitation could mimic high density.** The density comes mainly from O VII f being weak relative to i.
   - A strong UV field near 1630 Å pumps f into i in the same way.
   - Our SED has essentially no UV: the power law is cut below 0.1 keV, and the black body is at 1.5 keV.
   - So n ≳ 10¹³, and with it r ≲ 10¹² cm, assume no strong UV from the disc or the irradiated companion.
   - Buisson et al. flag the same bias without modelling it.
   - **`pion` cannot test this** (tried 2026-12-08).
     - Setup: a 3 eV black body with L_UV = 0.1 and 1 × L_X added to the SED, at n = 10¹⁰.
     - Result: O VII f/i went from 5.0 to 4.0 and 4.4, and Ne IX f/i from 9.1 to 7.8 and 8.8.
     - Reason: `pion` puts all the radiation at the centre. At the radius where low-density gas would sit
       (r ~ 10¹⁴ cm), central UV is diluted by about 10⁵.
     - The UV that matters is local, from the disc surface under the gas (dilution about 0.5).
   - Rough estimate for that local UV: an irradiated disc at 3×10¹¹ cm absorbing ~0.5% of 1.5×10³⁸ erg/s has
     T ≈ 10⁴ K. Whether that pumps the O VII and Ne IX f lines (1623 and 1270 Å) needs the He-like calculations
     of Porquet et al. (2001). Not done.
2. **The single-zone model misfits the individual lines** (D2.2): N VII about 7× too faint, O VII i about 2× too
   faint, O VII r and O VIII too bright. The O VII G ratio is about 4 in the data and about 1.3 in the model.
   - Possible causes: nitrogen overabundance (CNO-processed material), more than one zone, or resonance-line
     optical depth.
   - Test: a free N abundance, or two zones.
   - **N at 3× solar** (`sed_2019_nuM2_N3.json` with `pion_extra`, grid `pion_2019_nuM2_N3`; 2026-12-08):
     - ΔC 96.2 against 81.8 at solar, so +14.4 for one extra parameter (about 3.8σ).
     - log ξ (1.2), N_H (10²²) and n (10¹⁴; 10¹² disfavoured by 9.4) do not change; v moves to +500.
     - Predicted N VII rises from 4.6 to 14.4, against 36 measured.
   - **N at 10× solar** (grid `pion_2019_nuM2_N10`, fit `fit_2019_o12_lines_nuM2_N10.json`; 2026-12-08):
     - ΔC 100.7: +18.9 over solar, but only +4.5 over 3×. The data favour supersolar N, without fixing how much.
     - log ξ 1.2, N_H 10²², n 10¹⁴ unchanged (10¹² disfavoured by 8.4, 10¹⁵ within 0.5); v +600 km/s.
     - Predicted vs measured (10⁻⁶ ph cm⁻² s⁻¹): N VII 37.5 vs 36.4 [25.0, 49.5]; O VII r 15.8 vs 16.6;
       O VIII 9.8 vs 8.4; O VII i 20.5 vs 62.0 [43.4, 83.2]; Ne IX i 3.3 vs 8.0.
     - N is now matched. The remaining misfit is O VII i (and Ne IX i), so the high i/r ratios, which also drive
       the density, are what a second zone or the UV pumping of D2.6.1 would have to explain.
3. **Which absorber the emitter lies behind.** The lines are corrected with the full RGS absorber (Galactic +
   local), the same as the continuum. If the emitter lies outside the local absorber, its intrinsic fluxes, and
   so omeg, are up to about 2× lower in 2019. ΔC, ξ and n do not change.
4. **Two continuum pictures.**
   - `pion` is lit by the pn + NuSTAR M2 SED, a Compton-thick-covered source seen through a 0.15% leak.
   - The RGS continuum is a separate empirical bb + pow with a modest absorber.
   - Whether the gas sees the absorbed or the intrinsic SED is not tested; the intrinsic case is adopted, as in
     Buisson et al.
5. **Flare averaging.** The 2019 spectra include strong flares, so L, and with it ξ, varies by 10–100×. A single-ξ
   fit to time-averaged lines can be biased. Test: the flare/quiet split.
6. **Minor.** omeg is degenerate with N_H. `pion`'s internal L may ignore the `etau` cut-offs, as `par show` does,
   which would shift omeg by ≤ 40%. Parameter ranges come from ΔC on a grid, not from simulations; the lines
   themselves are independently detected at p < 2×10⁻⁴ (Phase C).

## D4 Comparison with the literature

| | Buisson et al. 2020 (arXiv:2007.14407) | This work |
|---|---|---|
| Data | same ObsIDs, RGS orders 1 + 2, unbinned, ISIS + MCMC | RGS orders 1 + 2, SPEX, optimal binning |
| Lines | N VII, O VII, O VIII; Ne IX tentative (75%) | the same; 13.53 Å (Ne IX i or Fe XIX) at ~3σ (order 2) |
| Line fluxes | observed (no absorber in the line model): N VII 9, O VII 13, O VIII 8 ×10⁻⁶ | observed: 9.2, 15.9, 3.2; intrinsic: 36, 66, 8.4 |
| Velocity | N VII +650 (−600/+680), O VII +450 (−1250/+1700) km/s | +400 (+300 to +600) km/s |
| Model | XSTAR 2.5 grid, cut-off power law Γ 1.5, E_cut 30 keV, solar abundances | `pion`, SED fitted to pn + NuSTAR, solar |
| log ξ | 1.35 ± 0.2 (Table 2: 1.3 −0.2/+0.3) | **1.2 (1.1–1.3)** |
| Density | n > 1.5×10¹¹ cm⁻³ (O VII R ratio: n_e > 4.1×10¹⁰) | **10¹³–10¹⁵** cm⁻³ |
| Detection | ΔC = 25 for the photoionised component | ΔC = 81.8 (lines only) |
| Ionising L | ≈ 2×10³⁸ erg/s (assumed; 15 kpc) | 1.5×10³⁸ (pn + NuSTAR M2, 13 kpc) |
| Location | 8×10⁹ (line width) < r ≲ 10¹³ cm | r ≈ 10¹¹–10¹² cm |
| Structure | "a hot accretion disc atmosphere or a component of the wind" | a thin skin or clumps at the binary scale |

- **ξ** agrees within the errors.
- **Line fluxes** agree once both are taken as observed. Our earlier comparison (Phase C) set their observed
  fluxes against our absorber-corrected ones.
- **Luminosity:** the strictly simultaneous NuSTAR fit supports their assumed near-Eddington luminosity.
- **Density and location:** the new result. The higher density places the gas about 10–100× closer than their
  upper limit. It shares the UV caveat (D2.6.1), which they also flag.
- **Significance:** our larger ΔC comes from fitting the lines only (no continuum freedom traded against the
  model). It needs simulations before it is quoted.
- **Other related results:**
  - Fe XXVI absorption (EW 17 ± 5 eV) from gas within (3–6)×10⁹ cm (Asai et al. 2024). This is a separate,
    much more highly ionised component; compare our 2020 dip result (−11.5 eV, `docs/phase_b_results.md`).
  - Burst distance 12.8 (+0.8/−0.6) kpc (Buisson et al. 2020b), supporting the 13 kpc used here.

## Still to do

- ~~Free nitrogen abundance~~: done (D2.6.2). 10× solar matches N VII; O VII i remains 3× under-predicted.
  Optional: a 30× grid, or a free-N fit between 3× and 10×, for an abundance range.
- ~~Significance of the 2020 Shallow hint~~: done, p = 0.050 over all phases (D2.3).
- Two-zone `pion` fit for the O VII i / Ne IX i excess (D2.6.2).
- A UV disc component in the SED (D2.6.1), needed only to claim the binary-scale location as robust.
- Deferred, because we follow Buisson et al.'s intrinsic-L framing:
  - the absorbed-SED scenario;
  - Compton scattering in the absorbers (`cabs`).
- Simulations for the significance of the `pion` fit; the +400 km/s check; the 2019 flare / quiet split.
