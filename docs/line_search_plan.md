# Line search plan — Swift J1858.6-0814, XMM-Newton 0865600201

*Drafted 2026-11-23. Replaces the ad-hoc blind searches of Apr–Jul 2026.*

> **Start here (status at 2026-11-23)**
> - **Done:** workspace cleanup and bug fixes on branch `cleanup/workspace-tidy` (**not yet committed**). Conda envs `henv` (HEASoft 6.37.1 / PyXspec) and `spex` (SPEX 3.08.03) are built; all three test suites pass; `zxipcf` model data is installed.
> - **Phase A done 2026-11-23 (except A6):** see `docs/phase_a_results.md`. No bursts; one eclipse; RGS masks built; optimal binning checked.
>   Found that the existing pn spectra are inconsistent or partly broken (background regions differ, a corrupted region keyword in the Feb files, biased flux split), so **all pn spectra need re-extraction** before Phase B.
> - **Not started:** Phases B–D. The old blind-search CSVs in `products/` are *not* results (see §0, and phase_a_results A2: the April pn searches used the corrupted spectra).
> - **Re-extraction done 2026-11-23** (SAS 22.1.0 installed; all checks pass; see phase_a_results "Re-extraction done").
> - **Phase B started 2026-11-23:** pn Persistent continuum passes the C-stat criterion (C = 68.6 vs 78.0 ± 12.5); see `docs/phase_b_results.md`. RGS Persistent passes too (C = 573 vs 589 ± 35; smoothed background + masks now in the SPEX pipeline). **Strategy adopted:** continuum emission shape from pn, frozen in RGS with one scale and N_H(local) free (RGS/pn = 1.02; C = 587 vs 590 ± 35). **Next:** XSPEC cross-check, other intervals (pn first, then RGS with frozen pn continuum).
> - **Open decisions (§8):** search engine split, pn-first or RGS-first, pn background, RGS order 2.

**Data:** XMM-Newton 0865600201, 2020-03-26/27, ~85 ks. EPIC-pn timing mode + RGS1/2.
Intervals: Full, Persistent, Shallow, Dipping, plus Dipping LowFlux/HighFlux.

**Method template: Caruso et al. 2026** (Caruso, Costantini, Degenaar & Díaz Trigo, A&A 705, A176; arXiv:2510.19177; XMM pn long look at the dipper 4U 1624-490). The preliminary analysis followed this paper, and this plan keeps it as the backbone. What they did:

- **Data:** pn timing mode only, checked for pile-up with `epatplot`. Source region RAWX 28–48. Background taken from RAWX 3–5 *during deep dips*, because the outer columns contain source photons. No RGS (their N_H is too high).
- **Fitting:** SPEX 3.08 with optimal binning (`obin`), 1σ errors, fits above 1.7 keV.
- **Model:** `hotgal * hotloc * xabs * (bb + pow + gaus)`, plus a dust-halo term (`etau`). `hotgal` is the Galactic absorber with N_H frozen; `hotloc` is a cold local absorber; `gaus` is a ~6.5 keV emission line with FWHM fixed at 0.23 keV. Your two-`hot` SPEX model mirrors `hotgal * hotloc`.
- **Intervals:** defined by light-curve shape (persistent, shallow dipping, two kinds of "clumps", deep dipping), with flux-resolved slices of the deep dip.
- **Joint fitting:** the continuum is tied across intervals and only the absorbers vary (`hotloc` N_H; `xabs` N_H, log ξ, covering fraction; velocity fixed to 0 because pn can't resolve it).
- **No blind line search and no line-significance test.** Absorption is modelled physically through `xabs`.

**How this plan differs from the template**

1. **Track 1 (primary):** reproduce the Caruso analysis on Swift J1858.6-0814 (Phase B + Phase D).
2. **Track 2:** add what Swift J1858.6-0814 makes possible.
   - Its lower N_H means **RGS is usable**: velocities and the soft-band lines Caruso couldn't access.
   - A **blind search with Monte Carlo significance** (Phase C) finds features `xabs` doesn't capture, and puts the Track 1 conclusions on a quantitative footing.

**Questions**
1. Are there statistically significant narrow emission or absorption lines in the pn and/or RGS spectra?
2. Do they change between Persistent, Shallow and Dipping (and Low/High flux within the dips)?
3. What produces them: a photoionised absorber (dips), a wind (blueshifted absorption), or a disc atmosphere (emission)?

---

## 0. Why the earlier results can't be trusted yet

| Problem | Evidence | Consequence |
|---|---|---|
| Continuum doesn't fit | SPEX pn Full: C = 7823 vs expected 709 ± 38. RGS Shallow: 1922 vs 965 ± 43 | Gaussian Δstat is measuring continuum mismatch, not lines |
| No look-elsewhere correction | Candidates have Δstat ≈ 5–8 across 1000–2000 grid points | See table below: pure noise produces peaks this size |
| Inconsistent setups | XSPEC: `tbabs*(nthcomp+diskbb)`, 1000 km/s lines. SPEX: `hot*hot*(bb+pow)`, 100 km/s lines | Results can't be compared between codes |
| Unstable under binning | Several RGS features change sign between grouped and ungrouped runs (e.g. 13.68 Å: +7.8 → −5.6) | Features aren't robust |
| Instrumental features not masked | pn candidates at 1.84–2.24 keV; RGS candidates at band edges and ISM edges (see §2) | Calibration and ISM structure can look like lines |
| Grouping | Min-20-count grouping with C-stat | Lower resolution and sensitivity for narrow lines |
| xabs BIC test invalid | The model with xabs gave a *worse* C than the model without it at the same DOF | The fit didn't converge; the "xabs not required" conclusion is void |

**Largest Δstat expected from noise alone** (one scan, perfect continuum, analytic approximation):

| Scan | Independent resolution elements | Typical max Δstat | 95th percentile | Needed for 3σ global |
|---|---|---|---|---|
| pn 0.7–7 keV, emission or absorption | ~60 | ~7.6 | ~12.4 | ~18 |
| RGS 7–36 Å, emission or absorption | ~410 | ~11.2 | ~16.1 | ~22 |

Scanning several intervals and several line widths raises these numbers further. The Monte Carlo step in §3 (C4) gives the exact thresholds.

---

## 1. Lines to look for

| Ion / line | λ (Å) | E (keV) | Notes |
|---|---|---|---|
| N VII Lyα | 24.78 | 0.500 | Seen in emission, redshifted, in the 2019 RGS data (Buisson et al. 2020: ObsIDs 0831791201 and 0831791701, not this observation; taken 2019-03-23 and 2019-04-13 per the XMM archive; the paper's "2018" is a typo; public since Sep/Oct 2019) |
| O VII He-α r / i / f | 21.60 / 21.80 / 22.10 | 0.574 / 0.569 / 0.561 | Seen in 2019. The f/i ratio constrains density. **Inside the RGS2 dead-CCD gap** |
| O VIII Lyα | 18.97 | 0.654 | Seen in 2019 |
| Fe XVII | 15.01, 17.05 | 0.826, 0.727 | |
| Ne IX He-α r | 13.45 | 0.922 | Hinted in 2019 |
| Ne X Lyα | 12.13 | 1.022 | **A pn residual near 1.02 keV appears in Full, Dipping, Shallow and Dipping-HighFlux.** RGS1 has no coverage there (dead CCD), so only RGS2 can check it |
| Mg XI He-α / Mg XII Lyα | 9.17 / 8.42 | 1.352 / 1.473 | |
| Si XIII He-α / Si XIV Lyα | 6.65 / 6.18 | 1.865 / 2.006 | pn calibration region (see §2) |
| S XVI Lyα | 4.73 | 2.62 | pn Shallow has a weak residual at 2.65 keV |
| Fe Kα (neutral, possibly broad) | 1.94 | 6.40 | Reflection |
| Fe XXV He-α | 1.85 | 6.70 | Typical of ionised absorbers in dippers |
| Fe XXVI Lyα | 1.78 | 6.97 | **NICER detected this line in absorption** (arXiv:2401.09664). First target for pn |

---

## 2. Phase A — Data checks before any fitting

- **A1. Literature check.** Partly answered: this observation's light curve appears as the inset in Fig. 1 of Castro Segura et al. ("Shedding far-ultraviolet light on the donor star…"). They don't analyse it, and Castro Segura provided the data. No X-ray spectral analysis of it is known so far. Still confirm on ADS by searching for the ObsID.
- **A7. Bursts and eclipses.** Swift J1858.6-0814 shows type I X-ray bursts (Buisson et al., NICER). Find and remove any bursts from every interval before extracting spectra. Mark eclipses in the light curve: they're candidate background intervals (see A2) and pin down the orbital phase of each dip. Use the inclination and mass ratio from Knight et al.'s eclipse mapping for the geometry.
- **A2. pn timing-mode calibration.**
  - Check `epproc.log` for the rate-dependent PHA (RDPHA), gain and X-ray loading corrections. `01_setup_and_reprocess.sh` runs `epproc` with defaults.
  - Treat **1.8–2.4 keV** (Si K and Au M edges) as calibration-dominated. Either add a systematic error there or exclude it from the scan.
  - Check whether the background region (RAWX 3–8) contains source photons. For bright timing-mode sources it's common not to subtract background. Caruso et al. found exactly this contamination and took background from RAWX 3–5 during deep dips. **Swift J1858.6-0814 eclipses** (21.3 h orbit; this 85 ks exposure should cover at least one eclipse), so an eclipse spectrum is an even cleaner background estimate. Check the light curve for eclipses.
- **A3. RGS coverage.**
  - Each RGS has a dead CCD: RGS1 CCD7 (about 10.5–13.8 Å) and RGS2 CCD4 (about 20.0–24.1 Å). Build a coverage mask.
  - Ignore the outer edges where effective area is tiny (below ~7 Å, above ~36 Å).
  - Mark the ISM edges: O K 22.8–23.5 Å, Fe L 17.1–17.6 Å, Ne K 14.3 Å.
  - The RGS1 + RGS2 order-1 spectra are the main data. Order 2 is optional for 5–15 Å.
- **A4. Binning.** Use unbinned or optimally binned spectra (Kaastra & Bleeker 2016: SPEX `obin`, `ftgrouppha grouptype=optimal`) with C-stat. Use the same binning in both codes. No min-20-count grouping for line work.
- **A6. Validation data.** Download the 2019 RGS observations Buisson et al. 2020 used (0831791201: 2019-03-23, 59 ks; 0831791701: 2019-04-13, 46 ks; flaring state; public, confirmed in the XMM archive). Reduce them with the same pipeline. The whole method in Phases B–C must recover their N VII, O VII and O VIII emission lines before any claim about 0865600201 is trusted. Comparing 2019 (flaring state) with 2020 (hard state) is also a science result in its own right.
- **A5. Exposure sanity.** Check that the LowFlux and HighFlux exposures add up to the Dipping exposure (a notebook cell already exists for this).

## 3. Phase B — Continuum (nothing goes to Phase C until this passes)

- **B0. Setup checklist (from the SPEX-conversion review, 2026-11-23). Do these before the first B1 fit:**
  - **pn fit band 0.7–8 keV** (Dipping_LowFlux from ~1 keV). SPEX treats the subtracted background as exactly known; the pn background is scaled ×7 (3 → 21 columns), so its noise matters where background is ≳10% of source (>8 keV: Cu/Zn lines, ~25%; <1 keV in deep dips, ~25%). 0.7–8 keV keeps Fe XXV/XXVI.
  - **RGS fit band 7–28 Å.** **RGS background:** use the *local* background **smoothed in wavelength**: `rgs{i}_bkgsm_o{n}_<interval>.fits` from `scripts/smooth_rgs_bkg.py` (noise-free; normalisation validated above 30 Å; tested free of narrow structure once the hot-pixel spikes in `rgs/bkg_spikes.json` are masked). **Apply the A3 masks**, which include these spikes. The rgsproc model background was tested and over-predicts by 10–20% above 20 Å, so it serves only as a systematic check, alongside raw local + W-stat (phase_a_results, "RGS model-background test"). The local background has scale ~1.3 and is 20–70% of counts above 15 Å in Persistent, so it is too noisy to treat as known (phase_a_results, "Review"). In the dips RGS is background-dominated above ~10–15 Å.
  - ~~RGS1/RGS2 cross-calibration~~: checked, already correct. `workflow.py` couples all norms and shapes and frees one instrument normalisation (`par -2 1 norm stat thawn`).
  - **Line components in multi-sector mode** must be added to and coupled in sector 2 too (known bug, §6).
  - Later (Phase C): add RGS order 2 to the SPEX files (`port_to_spex.py rgs --orders 1,2`), and make the null simulations resample the background as well as the source.
- **B1.** Start from the Caruso model and implement it identically in SPEX (primary) and XSPEC (cross-check):
  - Absorbers: `hotgal` (Galactic N_H frozen from HI4PI or the literature) × `hotloc` (local cold, free). In XSPEC, `tbabs` × `tbabs` with matching abundances.
  - Emission: `bb + pow` as in the paper, then test `dbb + comt` (`diskbb + nthcomp`) as an alternative and compare by ΔC.
  - Include the ~6.5 keV Gaussian (FWHM fixed at 0.23 keV) if residuals call for it.
  - A dust-halo term (`etau`) is probably unnecessary at Swift J1858.6-0814's lower N_H; test and drop it.
  - Unlike Caruso, also fit below 1.7 keV, since absorption is lower here, and use RGS.
- **B2.** Fit Persistent first, since it's the cleanest interval, then the other intervals.
- **B3. Acceptance criteria:**
  - C-stat within ~3σ of the expected C-stat. SPEX reports this directly; in XSPEC compute it from simulations.
  - No broad structure in the residuals.
  - XSPEC and SPEX agree on parameters within errors.
  - Record the results in a table for each interval.
- **B4.** Fit pn and RGS jointly in their overlapping band (about 0.6–2 keV) with a cross-normalisation constant, and check the two instruments agree.
- **B5. Dips** (following Díaz Trigo et al. 2006 and Caruso et al. 2026: dips come from changes in column density, ionisation and covering fraction of cold and ionised absorbers):
  - Consider redefining intervals by light-curve shape, as Caruso did (persistent / shallow / clumpy / deep dip), not by flux alone. Keep flux-resolved slices for the deepest dips.
  - Fit all intervals jointly with the continuum shape tied.
  - Let only the absorber change: neutral partial covering vs. `zxipcf`/`xabs`.
  - Redo the xabs/BIC comparison so the larger model starts from the smaller model's best fit. A correctly converged fit can never have ΔC < 0.

## 4. Phase C — Blind search, done properly

- **C1. Grid.** Step about one third of the instrument resolution:
  - pn: use the timing-mode FWHM measured from the RMF (A4: ≈115 eV at 1 keV, 180 at 4, 230 at 6, 255 at 7 keV, about 1.5–2× the imaging rule 0.15·√(E/6 keV)), about 100–130 points over 0.7–10 keV.
  - RGS: 0.02 Å steps over 7–36 Å, about 1450 points.
  - Line widths: unresolved (≤ 100 km/s), 1000 and 3000 km/s. Each width counts as extra trials.
  - Apply the masks from A2/A3.
- **C2. Scan.**
  - With the continuum frozen, fit only the Gaussian normalisation and allow it to be **negative** (absorption) as well as positive.
  - Record ΔC and its sign.
  - For the top candidates, refit the continuum and line together.
- **C3. Local significance.** For one extra free parameter, ΔC is approximately χ²₁, so local σ ≈ √ΔC. Report it, but never as the detection significance.
- **C4. Global significance by Monte Carlo** (the method of Pinto et al. 2016 and Kosec et al. for RGS line searches):
  - Simulate ≥ 1000 spectra from the best-fit continuum, ideally 10⁴ for claims above 3σ. Use the real response, background and exposure, and draw parameters from the fit covariance.
  - Refit the continuum on each fake spectrum and run the identical scan.
  - Record the maximum ΔC for each sign and width.
  - Global p-value = the fraction of simulations whose maximum ΔC is at least the observed value.
  - This is embarrassingly parallel, and fitting only the line normalisation keeps each step cheap.
- **C5. Sensitivity.** Inject lines of known equivalent width into simulated spectra and measure how often they're recovered. Quote equivalent-width upper limits for the key lines in §1 (Fe XXV/XXVI, O VIII, Ne X). Non-detections are publishable results.
- **C6. Robustness checklist for any candidate.** It must appear:
  - in RGS1 and RGS2 separately (where both cover it)
  - with both unbinned and optimal binning
  - in both XSPEC and SPEX
  - away from instrumental features and edges
  - with a plausible identification and a velocity consistent with the other lines.

## 5. Phase D — Physical modelling

- **D1.** Identify the surviving lines with a line list (SPEX or AtomDB) and check that their velocity shifts are consistent with each other.
- **D2. Photoionisation modelling** (Caruso et al. used `xabs` with N_H, log ξ and covering fraction free and velocity fixed at 0. With RGS, velocity can be left free):
  - Compute the ionisation balance from Swift J1858.6-0814's own SED (SPEX `xabsinput`) rather than the default SED.
  - Absorption: SPEX `pion`/`xabs`, or XSPEC `xstar`/`warmabs`.
  - Emission: `pion` in emission.
  - Scan a grid of (log ξ, N_H, v), as in the ULX wind papers, to get a ΔC map.
- **D3. Interval comparison.** Fit jointly with the continuum shape tied and the absorber free between Persistent, Shallow, Dipping, LowFlux and HighFlux. Test whether the dips are driven by N_H and ξ.
- **D4.** Compare with Buisson et al. 2020 (emission, log ξ ≈ 1.35, n > 1.5×10¹¹ cm⁻³) and the NICER Fe XXVI absorption line.

## 6. Tooling changes needed

- Make **PyXspec (`scripts/xspec_blind_search/`, now `archive/xspec_blind_search/`) the single engine for the blind search and Monte Carlo**, since Python makes simulation and parallelisation easy. Add:
  - optimal binning
  - masks
  - multiple line widths
  - null simulations
  - injection tests
  - one tidy results table per run.
- Use **SPEX** to cross-check the continuum and for photoionisation modelling (Phase D), which is where `pion`/`xabs` are strongest. Retire the SPEX blind search. If it's kept, fix it first: the pn grid stops at about 4 keV with the default 120 points, the Gaussian isn't added to sector 2 in multi-sector mode, and its line width (100 km/s) differs from XSPEC's (1000 km/s).
- Save results as CSV/JSON under `products/<obsid>/line_search/<run_id>/` with a manifest that includes the git commit.

## 7. Order of work

1. Install the environments; tests pass. **Check:** the test suites run green.
2. Phase A checks (literature, calibration, masks, rebinning). **Check:** mask file + note on pn background decision.
3. Persistent continuum in XSPEC and SPEX. **Check:** B3 criteria met.
4. Continuum for the other intervals + joint dip fit. **Check:** results table for all intervals.
5. Blind scan + Monte Carlo on Persistent. **Check:** global p-values + equivalent-width upper limits.
6. Repeat for Dipping/Shallow/flux-resolved; robustness checklist (C6). **Check:** candidate table.
7. Photoionisation modelling + interval comparison. **Check:** physical interpretation.

## 8. Decisions for you

- **Engine:** PyXspec for search and Monte Carlo, SPEX for physical modelling (recommended), or keep both in parallel.
- **Priority:** Fe XXV/XXVI in pn first (known target from NICER) vs. a full RGS soft-band search first.
- **pn background:** decided: subtract, RAWX 2–4, time-matched.
- **RGS order 2:** decided: include (only cross-check for Ne IX/Ne X/Mg XI).

## Reading list (in your reference library)

**Swift J1858.6-0814**

| Paper | Use in this plan |
|---|---|
| Buisson et al. — *Dips and eclipses in the X-ray binary Swift J1858.6-0814 observed with NICER* | Dip/eclipse phenomenology; interval definitions (B5) |
| Buisson et al. — *Discovery of thermonuclear (Type I) X-ray bursts … with NICER* | Bursts must be excluded from spectra (A7) |
| Castro Segura et al. — *Shedding far-ultraviolet light on the donor star and evolutionary state …* | **Shows this observation's light curve (Fig. 1 inset)**; system parameters |
| Buisson et al. 2020 — *Soft X-ray emission lines … observed with XMM-Newton RGS* | 2019 emission lines; validation set (A6) |
| Knight et al. — *X-ray eclipse mapping constrains the binary inclination and mass ratio …* | Inclination and mass ratio for geometry and wind interpretation (A7, D) |
| Asai et al. — *X-ray iron absorption line in Swift J1858.6-0814* | Fe XXVI target for pn (§1) |

**Methods and comparison sources**

| Paper | Use in this plan |
|---|---|
| Caruso et al. 2026 — *An XMM long look … 4U 1624-490* | **Method template** (Track 1) |
| Díaz Trigo et al. — *Spectral changes during dipping in LMXBs due to highly-ionized absorbers* | Dip model: ionised absorber changes (B5) |
| Psaradaki et al. — *Modelling the disc atmosphere of the LMXB EXO 0748-676* | **RGS disc-atmosphere emission modelling for a dipper: template for Phase D emission lines** |
| Knight et al. — *Eclipse mapping of EXO 0748-676* | Eclipse-mapping method comparison |
| Pinto et al. — *NGC 55 ULX, the missing link* and *XMM-Newton multi-year campaign on NGC 55 ULX-1 … RGS* | RGS line scan + Monte Carlo significance and photoionisation grid scans (C4, D2) |
| Smith et al. — *The XMM-Newton RGS spectrum of … Markarian 509* | RGS analysis and photoionised absorber practice |
| Fender — *Relativistic outflows from X-ray binaries* | Outflow and jet context |

## References

- **Caruso, Costantini, Degenaar & Díaz Trigo 2026, A&A 705, A176 — method template** — arXiv:2510.19177

- Buisson et al. 2020, RGS emission lines in Swift J1858.6-0814 (2019 ObsIDs 0831791201, 0831791701) — arXiv:2007.14407
- NICER Fe XXVI absorption in Swift J1858.6-0814 — arXiv:2401.09664
- Castro Segura et al. 2022, persistent UV outflow — arXiv:2203.01372
- Díaz Trigo et al. 2006, dips caused by changes in an ionised absorber
- Kaastra & Bleeker 2016, optimal binning
- Protassov et al. 2002, limits of likelihood-ratio and F-tests for line detection
- Pinto et al. 2016; Kosec et al. 2018+: RGS line scans with Monte Carlo significance
