# Swift J1858.6-0814: searching for X-ray winds in a dipping, eclipsing neutron star

High-resolution X-ray spectroscopy of the neutron-star low-mass X-ray binary Swift J1858.6-0814 with XMM-Newton. The main dataset is the 85 ks observation 0865600201 (2020 March 26), with EPIC-pn in timing mode and the RGS gratings. Two archival 2019 observations are used to validate the method.

**Question:** does the source show narrow emission or absorption lines from an ionised wind or disc atmosphere, and do they change between its persistent, dipping and eclipsing phases?

This is PhD research in progress. Data reduction and the line search with calibrated significance are complete; physical (photoionisation) modelling is next.

## Approach

A blind line search is easy to fool: a scan over thousands of wavelengths finds ΔC ≈ 8 "lines" in pure noise, and a poor continuum fit produces features everywhere. The first attempt fell into both traps (see [`archive/`](archive/README.md)). The analysis was rebuilt in phases, each with a pass/fail check before the next.

1. **Data checks.** Spectra re-extracted from one set of GTIs per time interval, in both time systems. Type I bursts and eclipses located. Background strategy chosen and tested: time-matched pn columns, and a smoothed RGS background whose assumptions are tested by simulation. RGS channel masks for dead columns, chip gaps, hot pixels and ISM edges.
2. **Continuum before lines.** Each fit must reach a C-statistic consistent with its expected value before any line is searched for. The pn constrains the continuum shape; RGS then measures lines and absorption edges. The absorption-driven dips are modelled with an absorber ladder in two independent codes (SPEX and XSPEC).
3. **Line search with calibrated significance.**
   - A numpy C-stat line scan, validated against SPEX to ΔC < 0.1, makes it feasible to simulate the entire search 10⁴ times.
   - Global (look-elsewhere-corrected) p-values come from those simulations, with continuum-shape uncertainty propagated from the pn.
   - Targeted tests and 90% limits are computed for the expected lines.
4. **Validation on known lines.** The 2019 observations, in which Buisson et al. (2020) reported N VII, O VII and O VIII emission, go through the identical pipeline.

## Results so far

- **No significant line in 2020** in the RGS (best: 25.9 Å, global p = 0.06) or in the pn Fe K band (90% limits |EW| < 23 / 26 eV on Fe XXV / XXVI absorption). This holds for every time interval and combination: Persistent, Shallow, dips (with the line in the dips absorbed or not), and all together.
- **The method recovers the 2019 lines blind.** O VII and N VII are the two highest peaks in the whole 7–28 Å scan, at ΔC 51 and 42, with global p < 2×10⁻⁴ from 6 000 simulations. The fluxes agree with Buisson et al.
- **The 2020 non-detections of N VII and O VIII are a sensitivity limit**, not a disappearance. Their flux is the same in both years, but the 2020 continuum is about 5× brighter, so the same line gives about 6× less ΔC.
- **A hint that the O VII triplet changed.** In 2019 it is almost all intercombination line (f/i ≈ 0.06: dense, photoionised gas). In 2020 that line is not detected. With the line velocity left free, the 2019 flux is disfavoured at 2.4–2.7σ; the earlier 3.7σ assumed a fixed velocity that puts the 2020 line on an RGS1 dead column. The total O VII flux is consistent with 2019.
- **Dips are neutral partial-covering absorption.** The column rises from 1.7 to about 9×10²² cm⁻² with dip depth, with no robust ionised layer. pn and RGS agree. The dips show none of the 2019 lines; an emitter outside the dip absorber at the 2019 N VII flux is excluded at about 3σ.
- **NICER comparison.** The NICER Fe XXVI absorption (Asai et al. 2024, same month) is in at most ~2σ tension with the pn limit.

Full numbers, tables and caveats are in [`docs/phase_b_results.md`](docs/phase_b_results.md).

## Repository layout

```
docs/
  line_search_plan.md      the analysis plan: problems with the first attempt, phases, pass criteria
  phase_a_results.md       data checks: extraction, backgrounds, masks, bursts and eclipses
  phase_b_results.md       continuum, absorbers, line search, 2019 validation, per-interval tests
  phase_d_results.md       photoionisation modelling (pion), the 2019 SED with NuSTAR, literature comparison
notebooks/                 01-07: the SAS reduction, step by step, with outputs
scripts/                   reduction shell pipeline + Python analysis tools (map: scripts/README.md)
  phase_a/                 data checks
  spex_port/               OGIP to SPEX conversion
  spex_cli/                SPEX fits, fast line scan, simulations, significance, limits
  xspec_cli/               XSPEC cross-checks and the pn Fe K search
  plots/                   figures and the HTML results page
archive/                   the superseded first line search, kept for context
data/, products/           raw ODFs and all generated products (git-ignored)
```

## Reproducing

**Environments.** Two conda environments (install [Miniforge](https://github.com/conda-forge/miniforge) first). SAS 22.1 is needed only to redo the reduction (`scripts/sas_init.sh`).

```bash
mamba env create -f environment-heasoft.yml   # XSPEC / PyXspec + FTOOLS  -> env "henv"
mamba env create -f environment-spex.yml      # SPEX + trafo + pyspextools -> env "spex"
```

**Data.** The ODFs are public in the [XMM-Newton Science Archive](https://nxsa.esac.esa.int/) (ObsIDs 0865600201, 0831791201, 0831791701). Put them in `data/<obsid>/`.

**Pipeline.** The reduction runs as the numbered scripts (`notebooks/01-07` walk through them). Each analysis script documents its inputs, method and outputs in its docstring; [`scripts/README.md`](scripts/README.md) lists them in order. For example, the 2019 recovery check:

```bash
cd scripts/spex_cli
for m in stage fit dumps validate scan; do python rgs_2019_check.py $m; done
python rgs_2019_check.py simulate --nsim 500 --seed 1    # run several seeds in parallel
python rgs_2019_check.py significance && python rgs_2019_check.py lines
```

**Tests.**

```bash
python -m unittest discover -s scripts/spex_cli/tests -p 'test_*.py'
python -m unittest discover -s scripts/spex_port/tests -p 'test_*.py'
```

## References

- Buisson et al. 2020, MNRAS 498, 68: RGS emission lines in 2019 (arXiv:2007.14407)
- Caruso, Costantini, Degenaar & Díaz Trigo 2026, A&A 705, A176: the interval-resolved absorber approach followed here
- Asai et al. 2024, PASJ: NICER Fe XXVI absorption (arXiv:2401.09664)
- Kaastra & Bleeker 2016, A&A 587, A151: optimal binning
