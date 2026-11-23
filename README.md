# Swift J1858.6-0814

Data reduction and spectral analysis of the XMM-Newton observation **0865600201** of the
dipping/eclipsing neutron-star LMXB Swift J1858.6-0814 (EPIC-pn timing mode + RGS).

**Science goal:** search the pn and RGS spectra for narrow emission/absorption lines
(e.g. from an ionised wind/absorber) and test whether they change between the
**Persistent**, **Shallow** and **Dipping** intervals (and Low/High flux within the dips).

## Pipeline

| Stage | Notebook (`notebooks/`) | Scripts (`scripts/`) | Status |
|---|---|---|---|
| Reprocess ODF, flare filtering | `01_reprocess_and_clean` | `01_setup_and_reprocess.sh`, `02_filter_high_background.sh` | done |
| RGS reduction | `02_rgs_reduction` | `02b_RGS_reduction.sh` | done |
| Pile-up check (pn timing) | `03_pileup_check` | `03_check_pileup.sh` | done |
| pn light curve + spectrum | `04_spectrum_lc_extraction` | `04_extract_lc.sh`, `04_extract_spectrum.sh` | done |
| Time- & flux-resolved spectra | `05_time_flux_resolved_extraction` | `05_*`, `06_*`, `03b_*`, `04b_*` | done |
| Grouping | `06_group_spectra` | `regroup_spectra.sh` | done |
| Energy-band LCs / HID | `07_energy_bands_hid` | `07_extract_energy_bands_lc.sh` | done |
| pn continuum fit + line search (XSPEC) | `10_pn_xspec_fit_line_search` | `xspec_blind_search/` | exploratory |
| RGS continuum fit + line search (XSPEC) | `11_rgs_xspec_fit_line_search` | `xspec_blind_search/` | exploratory |
| SPEX conversion | – | `spex_port/port_to_spex.py` | done (all 4 intervals) |
| SPEX continuum fit + line search | – | `spex_cli/run_workflow.py`, `../run_fit.sh` | in progress |

The shell scripts share setup via `scripts/sas_common.sh` and need `PROJECT_ROOT` and
`OBSID` set (`source scripts/setup.env`) plus an initialised SAS (`SAS_CCFPATH`).

## Layout

```
data/<obsid>/        raw ODF (gitignored)
products/<obsid>/    all generated products (gitignored)
  pn/{lc,spec,spex}/   rgs/{time_intervals,flux_resolved,spex}/
notebooks/           numbered reduction + analysis notebooks; logs/ holds script output
scripts/             SAS shell pipeline + Python tools (spex_port, spex_cli, xspec_blind_search)
external/            third-party reference code (original XSPEC gridsearch.tcl), not used directly
run_fit.sh           convenience wrapper around spex_cli/run_workflow.py
```

## Software environments

Two conda environments (install [Miniforge](https://github.com/conda-forge/miniforge) first):

```bash
mamba env create -f environment-heasoft.yml   # XSPEC/PyXspec + FTOOLS -> env "henv"
conda activate henv && ftgetmodeldata zxipcf latest   # only zxipcf needs data (2 MB; "all" is 22 GB)

mamba env create -f environment-spex.yml      # SPEX + trafo + pyspextools -> env "spex"
```

Use `henv` for the XSPEC notebooks and `scripts/xspec_blind_search`; use `spex` for
`scripts/spex_port` and `scripts/spex_cli`. SAS is only needed to redo the reduction.

## Quick start (SPEX)

```bash
conda activate spex
python scripts/spex_port/port_to_spex.py pn --obsid 0865600201 --interval Full --overwrite
python scripts/spex_cli/run_workflow.py --obsid 0865600201 --instrument pn --interval Full --run

# blind line scan (raise --blind-search-max-points for pn, default 120 stops at ~4 keV)
python scripts/spex_cli/run_workflow.py --obsid 0865600201 --instrument pn --interval Full \
    --binning min_counts --min-counts 20 --run --blind-search-run --blind-search-max-points 400
```

Details: `scripts/spex_cli/README.md`, `scripts/spex_port/README.md`,
`scripts/xspec_blind_search/README.md`.

## Tests

```bash
python -m unittest discover -s scripts/spex_cli/tests -p 'test_*.py'
python -m unittest discover -s scripts/spex_port/tests -p 'test_*.py'
python -m unittest discover -s scripts/xspec_blind_search/tests -p 'test_*.py'
```
