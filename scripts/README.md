# Scripts

The scripts are grouped by analysis phase (see `docs/line_search_plan.md`). The results of each phase are in `docs/phase_a_results.md` and `docs/phase_b_results.md`.

Conventions:
- Shell scripts need `source scripts/sas_init.sh`. That sets up HEASoft, then SAS 22.1, then `PROJECT_ROOT` and `OBSID`.
- Python tools take `--obsid` (default `0865600201`) and write to `products/<obsid>/`, which is git-ignored.
- SPEX runs on RGS data must be single-threaded. The scripts force `OMP_NUM_THREADS=1`, because SPEX segfaults otherwise.

## 1. Data reduction (SAS)

| Script | Purpose |
|---|---|
| `01_setup_and_reprocess.sh` | `cifbuild`, `odfingest`, `epproc` / `rgsproc` |
| `02_filter_high_background.sh` | pn high-energy background light curve and flare GTIs |
| `02b_RGS_reduction.sh` | RGS light curves, background flare check, optional GTI filtering |
| `03_check_pileup.sh` | pn timing-mode pile-up check (`epatplot`) |
| `04_extract_lc.sh` | pn source and background light curves |
| `make_interval_gtis.py` | **Single source of truth for time selections**: Persistent, Shallow, Dipping, Eclipse, flux states; GTIs in both TT (RGS) and TDB (pn) |
| `05_extract_time_spectra.sh` | All pn spectra (Full, intervals, eclipse, flux-resolved) in one pass |
| `03b_extract_rgs_time_spectra.sh` | All RGS spectra per interval (`RGS_INTERVALS="Full"` for observations without interval GTIs) |
| `07_extract_energy_bands_lc.sh` | Energy-band light curves for the hardness–intensity diagram |
| `regroup_spectra.sh` | Grouping (optimal or minimum counts) for quick-look fits |
| `check_spectra.py` | Sanity checks on every extracted spectrum |
| `08_extract_2019_pn.sh` | 2019 pn spectra (Full observation, no flare filter) for the 2019 SED |
| `09_nustar_2019.sh` | NuSTAR FPMA/FPMB spectra of the 2019 pairs (`nupipeline`, `nuproducts`; runs in `~/nustar_work`, because NuSTARDAS needs symbolic links that exFAT refuses) |
| `10_simultaneous_2019.sh`, `simultaneous_gti.py` | Strictly simultaneous pn + NuSTAR spectra (`spec_simult/`): XMM and NuSTAR overlap for only about half of each 2019 observation |
| `04_extract_spectrum.sh`, `06_extract_flux_resolved_spectra.sh`, `04b_extract_rgs_flux_resolved.sh` | *Superseded* by `05_` and `03b_`; kept because the reduction notebooks call them |

## 2. Phase A: data checks (`phase_a/`)

| Script | Purpose |
|---|---|
| `a2_background.py` | pn timing-mode background choice (RAWX columns, time-matched) |
| `a3_rgs_mask.py` | RGS channel masks: dead columns, chip gaps, hot pixels, ISM edges; line coverage table |
| `a4_optimal_binning.py` | Kaastra & Bleeker (2016) optimal binning for every spectrum |
| `a7_bursts_eclipses.py` | Type I burst and eclipse search in the pn light curve |
| `rgs_model_bkg_compare.py`, `rgs_model_bkg_test.sh` | rgsproc model background vs local background (rejected: over-predicts by 10–20% above 20 Å) |
| `../smooth_rgs_bkg.py` | Noise-free RGS background, smoothed per CCD segment, with simulation tests of the smoothing |
| `../rgs_mask_to_spex.py` | A3 masks to SPEX `ignore` commands |

## 3. SPEX conversion (`spex_port/`)

`port_to_spex.py` converts OGIP spectra into SPEX `.spo` / `.res` files via `trafo`. It writes multi-sector RGS files and uses the smoothed background by default. Unit-tested.

## 4. Phase B: continuum and absorbers

| Script | Purpose |
|---|---|
| `spex_cli/run_workflow.py`, `workflow.py`, `parse_log.py` | Generate, run and parse SPEX batch fits (pn W-stat, RGS C-stat, `obin`). Unit-tested |
| `spex_cli/absorber_fit.py` | Dip intervals: continuum frozen, absorber ladder (neutral, partial covering, plus ionised) |
| `xspec_cli/absorber_fit_xspec.py` | The same in XSPEC, from a grid of start points, as a cross-check |
| `spex_cli/rgs_absorber_fit.py` | RGS dip spectra with the pn continuum and absorber frozen |

## 5. Phase C: line search with calibrated significance

| Script | Purpose |
|---|---|
| `spex_cli/rgs_joint_fit.py` | Joint Persistent + Shallow RGS baseline (pn continuum, per-spectrum normalisations) |
| `spex_cli/rgs_line_scan.py` | Blind Gaussian scan in SPEX (the reference result) |
| `spex_cli/fast_line_scan.py` | **numpy C-stat line scan**, validated against SPEX (ΔC within 0.1), fast enough for 10⁴ simulations of the whole search |
| `spex_cli/check_look_elsewhere.py` | Self-tests of the scan and simulation machinery |
| `spex_cli/global_significance.py` | Look-elsewhere-corrected p-values from the simulations |
| `spex_cli/line_upper_limits.py` | 90% equivalent-width limits on the target lines |
| `spex_cli/fe17_absorption_test.py` | Targeted test: Fe XVII absorption (one ion, one velocity) |
| `xspec_cli/pn_shape_prior.py`, `spex_cli/rgs_shape_freedom.py` | RGS scans and limits with the continuum shape free within the pn constraint |
| `spex_cli/rgs_targeted_windows.py` | Targeted velocity windows at the expected lines |
| `xspec_cli/pn_fek_scan.py`, `pn_fek_freecont.py` | pn Fe K search (W-stat; v2 has each interval's own continuum and instrumental-line nuisance terms) |
| `spex_cli/rgs_2019_comparison.py` | Are the 2019 lines (Buisson et al. 2020) present in 2020? |
| `spex_cli/rgs_2019_check.py` | **Line-recovery check**: the 2019 observations through the same pipeline |
| `spex_cli/rgs_intervals_2020.py` | 2020 lines interval by interval and combined, with the line in the dips absorbed or not |
| `spex_cli/o7_triplet_check.py` | O VII triplet 2019 vs 2020 with the velocity free: dead-column coverage, i flux vs velocity, likelihood-ratio test |
| `spex_cli/rgs_order2_lines.py` | What RGS order 2 adds: lines below 19 Å with order 1 alone and with orders 1+2, 2019 and 2020 (`rgs_2019_check.py` and `rgs_joint_fit.py` take `--orders 12`) |
| `spex_cli/pion_emission_grid.py` | Phase D: SPEX `pion` emission grids (log ξ, N_H, n) ionised by an XSPEC continuum SED (`sed-xspec`, `grid --xil --nh --den`); reuses finished runs |
| `spex_cli/pion_emission_fit.py` | Phase D: fit the grids to RGS data on a velocity grid (`fit --lines-only`), and L_ion of an SED (`lion`) |
| `xspec_cli/pn_sed_2019.py` | 2019 ionising SED: pn alone or with NuSTAR (`--nustar`, `--simult`), three absorber models, L_ion |
| `xspec_cli/pn_fek_dips.py` | pn Fe K search in the dip intervals (v2 machinery, covering fraction fixed at 1 above 2 keV; `--bkg`, `--noinst`, `--emin`, `--pcf`) |

## 6. Figures (`plots/`)

`make_phase_b_figures.py`, `make_phase_c_figures.py`, `make_phase_d_figures.py`, `make_2019_check_figures.py` and `make_interval_figure.py` make the figures. `build_progress_page.py` builds a self-contained HTML results page from them.

## Tests

```bash
python -m unittest discover -s scripts/spex_cli/tests -p 'test_*.py'
python -m unittest discover -s scripts/spex_port/tests -p 'test_*.py'
```
