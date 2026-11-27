# Archive: the first line-search attempt (superseded)

This folder keeps the exploratory line search from early 2026. It is not part of the current pipeline. It stays in the repository because it shows why the method was rebuilt.

| Item | What it was |
|---|---|
| `notebooks/10_pn_xspec_fit_line_search.ipynb` | XSPEC continuum fit and blind Gaussian scan on the pn spectra |
| `notebooks/11_rgs_xspec_fit_line_search.ipynb` | The same on the RGS spectra |
| `xspec_blind_search/` | PyXspec blind-scan engine used by those notebooks (its unit tests still pass) |
| `run_fit.sh` | Convenience wrapper around `scripts/spex_cli/run_workflow.py` with its SPEX blind-search mode |

## Why it was replaced

`docs/line_search_plan.md` §0 sets out the problems in full. In short:

- **Poor continuum fits.** For example, SPEX pn C = 7823 against 709 expected. A Gaussian's ΔC was measuring continuum mismatch, not lines.
- **No look-elsewhere correction.** Candidates with ΔC ≈ 5–8 over 1000–2000 trials are what noise alone produces.
- **Unstable results.** Features changed sign between grouped and ungrouped spectra.
- **No instrument masks.** Candidates fell on chip gaps, dead columns and ISM edges.

The current analysis (`scripts/phase_a`, `scripts/spex_cli`, `scripts/xspec_cli`) fixes each of these. It adds data checks, continuum fits that pass a goodness-of-fit test before any line search, a fast C-stat engine validated against SPEX, and Monte Carlo simulations of the full search.

Paths inside the notebooks were updated to point at `archive/xspec_blind_search/`. They were not re-run after the move.
