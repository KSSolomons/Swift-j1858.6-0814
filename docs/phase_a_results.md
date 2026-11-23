# Phase A results — Swift J1858.6-0814, XMM 0865600201

*2026-11-23. Companion to `docs/line_search_plan.md` §2. Scripts: `scripts/phase_a/`; outputs (gitignored):
`products/0865600201/phase_a/{a2,a3,a4,a7}/`. Run with the `henv` python; A4 also needs HEASoft initialised.*

## Summary

| Check | Result | Action needed |
|---|---|---|
| A7 bursts | **No type I bursts.** No 1 s or 4 s excursion consistent with a burst; max 10 s rate 11.7 c/s vs median 7.4 | None. The burst-exclusion GTI file is empty |
| A7 eclipse | **One eclipse (cycle 12), seen as predicted.** Totality 4062 s (0.5–10 keV), O−C = +4 ± 17 s | Use it for the background check (done) and orbital phase |
| A7 interval overlap | **Eclipse ingress/egress overlap "Shallow" by ~200 s (0.5–2 keV) / ~75 s (0.5–10 keV)** | Trim Shallow at re-extraction |
| A2 calibration | epproc defaults (SAS 22.1.0): RDPHA **on**, X-ray loading **correctly zero**, CTI/gain on. Warnings benign. At ~8 c/s, pile-up and RDPHA are minor | None |
| A2 background | **Must subtract.** True background is 25% of source at 8–10 keV (Cu/Zn instrumental lines), 4–5% at 6–8 keV, 25% at 0.5–1 keV in Dipping. RAWX 3–5 holds measurable source leak | **Decision: background region** (recommend RAWX 2–4, time-matched) |
| A2 existing spectra | **Inconsistent and partly broken products** (see below) | Re-extract all pn spectra with one config |
| A3 RGS mask | Mask files written. Usable 7–36 Å: RGS1 o1 84%, RGS2 o1 83%. Every §1 line has ≥1 usable RGS order (Si XIII/XIV out of band) | Use the masks in Phase C |
| A4 binning | pn `opt`: ~90 groups, 0.5×FWHM. RGS `opt`: 0.6–1×FWHM. **The old min-20 RGS grouping was 1–70×FWHM in the interval spectra** | Stop using min-20. RGS background handling (W-stat) |
| A5 exposure | pn Low+High = Dipping − 46 s (fine). **RGS Low+High is 1.1–2.2 ks short and uses a different time selection from pn** | Fix flux split (below) |
| A1 literature | Castro Segura et al. show only the light curve (same RAWX 27–47 selection), no spectra. Their text says "2021 March 26", a typo for 2020 (their MJD 58934.3). Buisson+2020 ObsIDs confirmed: **0831791201, 0831791701**. XMM archive: 2019-03-23 (59 ks) and 2019-04-13 (46 ks), public since Sep/Oct 2019; the paper's "2018" is a typo | ADS full-text search for the ObsID is still worth one look |
| A6 validation data | Not started: needs SAS, which isn't on this machine | — |

## A7 — Bursts and eclipses (`a7_bursts_eclipses.py`)

- Burst search: Poisson excess of each 1 s / 4 s bin over a 300 s running median, threshold p < 10⁻⁷ per bin.
  - 1 s: no candidates (min p = 10⁻⁵·⁹ over 82 801 bins; consistent with noise).
  - 4 s: one bin at 10⁻⁷·¹ (rel. t = 14 680 s, inside a dip). It's ~10 s of the soft band recovering to the unabsorbed level (~8 c/s), i.e. dip variability. A type I burst would be ~10× persistent with a ~40 s exponential tail (Buisson+2020).
- **Ephemeris gotcha:** Buisson+2021 gives mid-eclipse as NICER MET 195786918.1 s **and** "MJD 58924.052269". These disagree by 69.2 s (= TT−UTC): the MJD is UTC. With the UTC value the O−C is +73 s (4σ). With the MET-derived TT/TDB value (MJD 58924.0530704) it's +4 s.
  - Ephemeris used: P = 76841.3 ± 1.4 s; t_ec = 4098 ± 18 s; i = 80.9°, q = 0.140 (Knight+2022).
- Measured (t10/t90 crossings, 20 s bins):

  | band | ingress t90→t10 | egress t10→t90 | totality | in-eclipse / out |
  |---|---|---|---|---|
  | 0.5–2 keV | 187 s | 133 s | 4099 s | 3.8% |
  | 2–10 keV | 58 s | 67 s | 4045 s | 5.0% |
  | 0.5–10 keV | 113 s | 121 s | 4062 s | 4.3% |

  Transition durations are rough: they moved by up to ×2 when the analysis window was recentred by 69 s (pre-eclipse variability sits close to the soft ingress). The qualitative result is robust: longer transitions in soft X-rays, as in Knight+2022 (ablated companion layer). Totality matches t_ec = 4098 ± 18 s.
- Orbital phase of the intervals: Dipping covers φ ≈ 0.55–0.93 (pre-eclipse dips, as in the NICER data), the eclipse φ ≈ 0.97–0.03, Persistent φ ≈ 0.16–0.36. There are two short dips at φ ≈ 0.40 and 0.58 of the next orbit, inside "Shallow".
- Totality GTI (±100 s margin): `phase_a/a7/gti_eclipse_totality.txt` = MET 701628754.2–701632616.0.

## A2 — pn calibration and background (`a2_background.py`)

**Calibration (epproc.log):** `withrdpha=yes` (100 s bins) is the recommended timing-mode energy-scale correction, and replaces `epfast` (`runepfast=no`, correct). The X-ray loading correction was requested, but its coefficients are zero because the offset map was taken with the Closed filter, so no source light got into it. Gain/CTI (long-term, temperature, pattern offset) are on. RAWX 1 is entirely flagged (FLAG≠0).

**Background.** I compared the background columns out of eclipse (Persistent) with eclipse totality, when the direct source is blocked. Rates are scaled to the 21 source columns, in c/s:

| | 0.5–1 | 1–2 | 2–4 | 4–6 | 6–8 | 8–10 | 10–12 keV |
|---|---|---|---|---|---|---|---|
| Source, Persistent | 1.30 | 3.19 | 2.16 | 0.85 | 0.40 | 0.18 | 0.06 |
| RAWX 3–8, eclipse (true bkg) | 0.072 | 0.051 | 0.037 | 0.021 | 0.017 | 0.045 | 0.009 |
| Source leak into RAWX 3–5 | 0.002 | 0.030 | 0.021 | 0.018 | 0.013 | 0.011 | 0.005 |

- True background as % of source: Persistent/Shallow 5 / 1.6 / 1.7 / 2.4 / 4.3 / **25** / 16 %; Dipping **25** / 7 / 3.6 / 2.9 / 4.7 / **28** / 17 %. The 8–10 keV excess is the Cu Kα / Zn Kα instrumental lines (8.25–8.75 keV), present in source columns during eclipse too.
- Leak by region (out-of-eclipse minus eclipse, raw c/s in that region): RAWX 2–3: 0.002 ± 0.003 (none); 2–4: 0.007 ± 0.003; 3–5: 0.011 ± 0.003; 58–63 and 9–20: larger.
- The edge background rises ~15% across the observation (χ² = 27/16 for a constant), so use time-matched background.
- Source columns during totality are 1–4% (of Persistent) above the particle background: scattered/halo emission, consistent with Buisson+2021's ~2%.
- **Recommendation:** subtract background from **RAWX 2–4, extracted with the same GTIs as each source spectrum** (leak ≈ 0.5% of source, mostly a normalisation effect). Use the eclipse spectrum as a cross-check. This is the "pn background" decision in plan §8.

**Problems found in the existing pn spectra:**

1. **Background region differs by product.** Interval spectra: RAWX 3–5. Full spectrum: RAWX 1:3 (really 2–3) with PI ≥ 200 instead of 500. `scripts/sas_common.sh` now says 3–8, so a rerun would give a third version.
2. **Feb-2026 `*_grp.fits` and the `Eclipse` spectra have a corrupted region keyword.** Events are RAWX 27–35 + 39–47 (pile-up excision on; verified: exactly 52 191 counts in Persistent), but the DSS reads `RAWX = :36),(38:47`. So BACKSCAL covers ~45 columns instead of 18 (background over-subtracted ×2.5) and arfgen saw the PSF core as included (ARF normalisation off by ~2.5× and its energy-dependent core correction missing). The excision was on until 2026-04-27, so **the April XSPEC pn blind searches (CSVs dated 13–21 Apr) almost certainly ran on these spectra.**
3. **The flux-resolved split is biased** (`06_extract_flux_resolved_spectra.sh`). Each 1 s bin is classified by `RATE ≥ 4.38` on an `epiclccorr` **background-subtracted** light curve. A single background event in a second subtracts ~7 c/s, so seconds containing background events go almost entirely to LowFlux: HighFlux background is 0.008 c/s vs 0.05–0.07 elsewhere (76 + 1217 = 1293 = all Dipping background counts). On 1 s bins the split is also mostly Poisson noise (at 3 c/s, 18% of seconds have ≥ 5 counts).
4. **RGS flux-resolved GTIs differ from pn** (A5): RGS applies its own GTI cleanup, so its High/Low exposure ratio is 0.32 vs pn 0.55.

**Re-extraction spec (needs SAS):** one config for every interval. Source RAWX 27–47, no excision. Background RAWX 2–4, same GTIs. PI 500–12000. Trim Shallow by the eclipse transitions. Flux split on ≥ 50–100 s bins of the *non-background-subtracted* source rate, with the same GTI files used for pn and RGS. A no-SAS fallback is possible (histogram PI from the event file and reuse the existing RMF/ARF, which depend only on the region), but validate it against one SAS spectrum first.

## A3 — RGS coverage mask (`a3_rgs_mask.py`)

Per-channel effective area comes from each response (flat-in-λ source), combined with the QUALITY flags of every interval spectrum. Files: `phase_a/a3/rgs{1,2}_o{1,2}_mask.csv` (bits: 1 out of band, 2 dead channel → ignore, 4 gap ≥ 0.1 Å + 0.05 Å pad → don't scan, 8 near dead column / area dip → flag, 16 ISM edge → flag).

- Hard-masked gaps (order 1):
  - RGS1: 10.45–13.78 (CCD7), 16.99–17.19, 20.67–20.88, 24.62–24.84, 28.85–29.09, 33.36–33.89 Å.
  - RGS2: 9.84–10.08, 16.32–16.53, 19.96–24.07 (CCD4), 28.04–28.26, 32.49–32.72 Å.
- Single dead columns are numerous, especially in RGS1 (hundreds of channels). They have zero area in the response, so they are ignored, not padded. A line candidate within 0.05 Å of one is flagged for the C6 checks.
- Coverage of §1 lines (o1 / o2; ok, flag, MASKED):

  | line | RGS1 o1 | RGS2 o1 | o2 |
  |---|---|---|---|
  | N VII 24.78 | MASKED (chip gap) | flag | – |
  | O VII r / i / f | ok / flag / ok | MASKED | – |
  | O VIII 18.97 | flag | ok | RGS1 flag |
  | Fe XVII 17.05 | MASKED | flag (ISM) | flag |
  | Fe XVII 15.01 | ok | flag | ok (RGS2) |
  | Ne IX 13.45 | MASKED | ok | ok (RGS2) |
  | Ne X 12.13 | MASKED | ok | ok (RGS2) |
  | Mg XI 9.17 | flag | flag | ok (both) |
  | Mg XII 8.42 | ok | ok | ok (RGS2) |

  **Consequence for C6** ("seen in RGS1 and RGS2"): it is only possible for a few lines (Mg XII, O VIII, Fe XVII 15.01). For the rest, use order 2 or pn, or say explicitly that the line is single-instrument. Order 2 earns its place for Ne IX/Ne X/Mg XI, which settles that §8 question in favour of including it.

## A4 — Binning (`a4_optimal_binning.py`)

- **The pn timing-mode resolution is worse than the plan assumed.** Measured from the RMF: FWHM ≈ 115 eV at 1 keV, 140 at 2, 180 at 4, 230 at 6, 255 at 7 keV, about 1.5–2× the `0.15·√(E/6)` rule in plan C1. So the pn grid step and the trials estimate in §0 should use the RMF values (fewer independent elements, ~40 rather than ~60).
- `ftgrouppha grouptype=opt` (new files in `phase_a/a4/`, originals untouched):
  - pn: 83–97 groups in 0.7–10 keV, median width 0.5×FWHM (max 0.6).
  - RGS: 120–350 groups, median 0.6–1.0×FWHM.
- min-20 grouping:
  - pn: 1100–1800 groups (finer than needed, harmless).
  - RGS: **1–3×FWHM in Persistent/Dipping, up to 70× in Dipping-LowFlux o2 (one group)**. This likely explains the RGS features that changed sign between grouped and ungrouped runs (§0).
- **W-stat hazard:** RGS `opt` spectra have 40–160 groups with zero background counts. XSPEC `cstat` with a background file is W-stat, which is biased in that situation. Options: model the RGS background as a fixed smooth component, or use SPEX's convention. Decide before Phase B.
- SPEX `obin` and ftgrouppha `opt` implement the same algorithm but won't produce identical bins. For the scan, either run both codes on native channels (C-stat valid unbinned, identical by construction) or export the ftgrouppha grouping to SPEX. I haven't compared obin with opt yet.

## Decisions for you

1. **pn background region:** RAWX 2–4 time-matched (recommended), 2–3 (zero leak, fewer counts), or eclipse-only (cleanest, but 3.9 ks and the background drifts).
2. **Re-extraction:** install SAS here, or run the reduction scripts where SAS exists, with the spec above. Or build the no-SAS Python fallback.
3. **RGS order 2:** A3 says include it (it's the only cross-check for Ne IX/Ne X/Mg XI).
4. **RGS background in XSPEC:** fixed background model vs W-stat.

## Follow-up (2026-11-23, later): decisions applied, more problems found

**Decisions taken:**
- pn background is RAWX 2–4, time-matched (`sas_common.sh`).
- ~~RGS background stays the rgsproc one … scale 0.033, effectively noiseless …~~ **WRONG, corrected in the review below** (the 0.033 came from the old NET spectra, which have no per-channel BACKSCAL).
- RGS order 2 is included.

**Two more problems found:**
1. **All RGS interval spectra (including `time_intervals/Full`) are NET.** `03b`/`04b` ran rgsproc with `bkgcorrect=yes`, so the source spectra are background-subtracted (`HDUCLAS2=NET`, 70–570 negative channels each). C-stat is invalid on these, and the tools also load BGSPEC, so the background was most likely subtracted twice. This affects every earlier RGS interval fit and search. Only the pipeline `P…SRSPEC…` files are proper totals.
2. **Time systems.** RGS event lists are spacecraft TT; `pn_clean.evt` is barycentred TDB, and TT−TDB = 72.6–80.7 s here. The old RGS interval/flux selections used TDB times on TT events: they were offset by ~75–81 s, and the 10 s flux split was effectively scrambled.

Note also how faint RGS is: the Persistent interval has ~2 200 (RGS1) / ~2 900 (RGS2) source counts in total, and Dipping-LowFlux ~200. Line sensitivity in the soft band will be limited; C5 upper limits will matter.

**New pipeline (one config, shared time selections):**

| Step | Command | Needs |
|---|---|---|
| 1 | `python scripts/make_interval_gtis.py` → `products/<obsid>/gti/<name>_{tdb,tt}.fits` | henv python (done) |
| 2 | `scripts/05_extract_time_spectra.sh`: all pn spectra (Full, Persistent, Shallow, Dipping, Eclipse, Dipping_Low/HighFlux) | SAS + HEASoft |
| 3 | `scripts/03b_extract_rgs_time_spectra.sh`: all RGS spectra, same intervals, `bkgcorrect=no` | SAS + HEASoft |
| 4 | `python scripts/check_spectra.py`: region keywords, BACKSCAL ratios, exposures vs GTIs, background-rate consistency, RGS total counts, RGS/pn exposure ratios | henv python |
| 5 | `python scripts/phase_a/a4_optimal_binning.py`, `a3_rgs_mask.py`: rerun on the new spectra | henv |

- `04_extract_spectrum.sh`, `06_extract_flux_resolved_spectra.sh` and `04b_extract_rgs_flux_resolved.sh` are now stubs that exit (their code is kept below the stub for reference).
- Steps 2–3 **move** old products to `*_superseded_<timestamp>/`; nothing is deleted.
- On the current (old) products `check_spectra.py` reports 42 failures, which is the problem list above.
- The new flux split: 50 s bins of the raw source rate; threshold 0.5 × Persistent mean = 4.04 c/s; Low 20.9 ks / High 7.85 ks in ~30 segments each. Shallow is trimmed by the eclipse transitions (±50 s).

**SAS install (not yet downloaded; mobile data):**
- SAS 22.1.0, the same build as the February reduction, for Ubuntu 24.04 (runs on glibc 2.43): `https://xmm-tools.cosmos.esa.int/external/xmm_sas/sas/22.1.0/Linux/Ubuntu24.04/sas_22.1.0-a8f2c2afa-20250304-ubuntu24.04-gcc13.3.0-x86_64.tgz` (1.53 GB; HEAD-checked 200 OK). `sasdownloads.cosmos.esa.int` no longer resolves.
- Prerequisites missing here: Perl modules Switch, Shell, CGI (system perl 5.40), and Python 3.12 (base is 3.14). Plan: a conda env `sas` with python 3.12, the `sas_22.1.0_python_packages.txt` list and a perl with those modules. Initialise HEASoft (henv) before `setsas.sh`.
- CCF: ESA's rsync is down, so use anonymous SFTP at `ftp-bdt.cosmos.esa.int:22` (`/XMM-Newton_public/ccf/valid`, 2.9 GB; port reachable). Only the 128 files listed in `data/0865600201/ccf.cif` are needed (roughly 0.5–1 GB, not measured). Fetching exactly those also reproduces the February calibration.

## Re-extraction done (2026-11-23)

SAS 22.1.0 is installed (`source scripts/sas_init.sh`). Pipeline run: `make_interval_gtis.py` → `05` (pn, 36 min) → `03b` (RGS, 10 min) → `check_spectra.py`: **0 failures**. The old products were moved to `pn/spec_superseded_20261123_150805/`, `rgs/time_intervals_superseded_*` and `rgs/flux_resolved_superseded_*`.

- pn: source RAWX 27–47, background RAWX 2–4, time-matched. The background rate per column is consistent across intervals within ~3σ; the remaining spread is the slow ~15% rise over the observation seen in A2. Dipping_HighFlux background is now 0.0147 c/s/col (was 0.008, biased).
- RGS: all TOTAL spectra. The RGS/pn exposure ratio is 1.00–1.02 for every interval (it was 0.32 vs 0.55 for the flux split), so pn and RGS now cover the same times.

| Interval | pn src counts | pn bkg (scaled) | pn rate | RGS1 / RGS2 o1 counts |
|---|---|---|---|---|
| Persistent | 128 658 | 6 056 | 8.30 c/s | 2 993 / 3 372 |
| Shallow | 281 837 | 12 324 | 8.55 | 6 232 / 7 036 |
| Dipping | 97 509 | 9 314 | 3.44 | 2 128 / 1 865 |
| Dipping_LowFlux | 48 223 | 6 863 | 2.36 | 1 079 / 789 |
| Dipping_HighFlux | 48 719 | 2 401 | 6.32 | 1 017 / 1 031 |
| Eclipse | 1 451 | 1 147 | 0.39 | 176 / 145 |

The pn `opt` grouping is 84–97 groups at ~0.5×FWHM (Eclipse: 62 groups). The `_grp.pha` files from 05/03b use `opt`. The SPEX files (`port_to_spex.py`) must be regenerated from these new spectra before Phase B. The 2019 ODFs (0831791201, 0831791701) are downloaded but not yet processed (odfingest/epproc/rgsproc).

## Review of this session's work (2026-11-23, evening)

Checked my own claims against the data. One substantive error:

**RGS background was badly underestimated.** On the new TOTAL spectra the background scale (source/background region × exposure) is **1.24 (RGS1) / 1.33 (RGS2)**, not 0.033. Background as a fraction of source-region counts, order 1:

| | 7–10 Å | 10–15 | 15–20 | 20–25 | 25–28 | 28–30 | 30–36 |
|---|---|---|---|---|---|---|---|
| Persistent RGS1 | 7% | 11% | 21% | 46% | 69% | 83% | 96% |
| Persistent RGS2 | 6% | 8% | 22% | 26% | 57% | 95% | 98% |
| Dipping RGS1/2 | 17/27% | 55/31% | 50/66% | 84/100% | ~80% | ~90% | >100% |
| LowFlux RGS1/2 | 40/66% | 122/79% | 84/114% | 109/156% | ~80% | ~93% | >100% |

Raw background counts are only ~25–170 per band, and scaled by >1. So the background noise is as large as the source noise wherever the background is significant. Consequences:
- The earlier advice ("keep the rgsproc background, it is noiseless, W-stat bias negligible") is withdrawn.
- **Recommended instead:** rgsproc's **model background** (`withbackgroundmodel=yes`, from the RGS background templates, which are in `~/sas/ccf`). It's noise-free, so it matches SPEX's treatment of a subtracted background as known. Validate it against the local background spectrum (normalisation and shape, especially >28 Å where the source is negligible) before using it. Fallback: the local background with XSPEC W-stat and `bmin` grouping (≥1 background count per group).
- **Science reach:** in the dips RGS is background-dominated above ~10–15 Å, so soft-line constraints in Dipping/LowFlux will be weak. Persistent/Shallow carry the RGS science; the dips are effectively pn-only plus RGS <15 Å.
- The band cut (7–28 Å) stands, but even 20–28 Å is 25–70% background in Persistent.

**Checked and fine:**
- RGS event lists are TT (`TIMESYS=TT`, `TASSIGN=SATELLITE` in STDGTI), so the TT GTIs are correct.
- RGS1 has no flare GTI by design (`FILTER_RGS1="no"` in 02b): its background never exceeds 0.33 c/s.
- A3 masks are identical when rerun on the new spectra.
- The pn background claims (scale 7.0, fractions from events) were computed directly and stand.
- The SPEX files match the OGIP net counts.

**Still unverified:** that SPEX treats the subtracted background as exactly known (check the SPEX manual before relying on it).

## A6: 2019 validation data reprocessed (2026-11-23)

`01_setup_and_reprocess.sh` (cifbuild with the current valid CCF set → odfingest → epproc → rgsproc at the source position) ran cleanly for both observations; outputs are in `products/0831791201/` and `products/0831791701/`. RGS order-1 pipeline spectra (TOTAL counts, whole observation, no flare filtering yet):

| ObsID | RGS1 counts / exp | RGS2 counts / exp | RGS rate |
|---|---|---|---|
| 0831791201 (2019-03-23) | 3 784 / 58.1 ks | 3 422 / 58.1 ks | 0.06–0.065 c/s |
| 0831791701 (2019-04-13) | 3 376 / 44.9 ks | 3 048 / 44.9 ks | 0.07–0.075 c/s |
| 0865600201 (2020, for comparison) | 12 120 / 85.1 ks | 13 150 / 85.2 ks | 0.14–0.15 c/s |

The 2019 RGS count rates are about half of 2020's. Buisson et al.'s lines were found in data this faint, which is a useful calibration of what's detectable. Next for A6: flare filtering, then the same background treatment (model vs local), then the line search must recover N VII / O VII / O VIII.

## RGS model-background test (2026-11-23)

`scripts/phase_a/rgs_model_bkg_test.sh` reran rgsproc with `withbackgroundmodel=yes` (Full, Persistent; test output in `rgs/bkgmodel_test/`). `rgs_model_bkg_compare.py` compares the model background (MBSPEC, template-based) with the local background (BGSPEC), both scaled to the source region (plot: `rgs/bkgmodel_test/rgs_model_vs_local_bkg.png`).

- **Above 30 Å the source is negligible**, so the observed source-region counts are the true background. There the **local background matches** (−0.5, +0.8, +0.6, +0.2σ for Full/Persistent × RGS1/2), while the **model over-predicts by 10–20%** (−4.0σ and −3.3σ in Full; −0.6σ and −2.2σ in Persistent).
- **20–28 Å:** model and local agree to ~0–30% (model/local 0.86–1.33).
- **7–20 Å:** local is ~1.5–2× the model. This is probably source light in the local background region (RGS grating-scattering wings are strongest at short wavelengths; the difference is 3–5% of the source counts). It's a continuum-level effect of a few per cent, irrelevant for narrow lines.

**Conclusion:** the model background is not better for this observation. It's biased high exactly where the background dominates (>20 Å: N VII, O VII, O VIII), and that's where the lines are. **Recommended:** use the **local background, smoothed in wavelength** (per RGS, per order, normalised per unit BACKSCAL so dead columns and gaps are respected), giving a noise-free background whose normalisation the >30 Å test validates. Use the raw local background with XSPEC W-stat, and the model background, as systematic cross-checks on the final line results.

## Smoothed RGS background, with tests (2026-11-23)

`scripts/smooth_rgs_bkg.py` writes `rgs{1,2}_bkgsm_o{1,2}_<interval>.fits` next to each RGS spectrum (RATE, `POISSERR=F`, STAT_ERR = smoothing error ≈ 12–18%/channel, correlated). Raw files are untouched. Report: `rgs/bkg_smooth_report.json`, plot `rgs/bkg_smooth_check.png`.

- **Method:** shape from the Full-observation local background. Density per unit BACKSCAL, Gaussian σ = 0.3 Å (~10× the RGS resolution), smoothed separately within each CCD segment (split at ≥5 dead channels), so chip steps and gaps are kept. Each interval gets one normalisation per RGS/order from its own raw counts.
- **Is smoothing safe? (your question)** Smoothing deletes any background structure narrower than ~0.3 Å, so it was tested by scanning raw vs smooth at 0.05/0.1/0.2 Å against 500 Poisson simulations each.
  - **First pass: failed** for RGS1 o1, RGS2 o1 and RGS2 o2 (p down to 0.000–0.002). The cause is **hot pixels not flagged by rgsproc**: RGS1 37.0 Å; RGS2 27.65 and 30.72 Å; RGS2 o2 6.62–6.75 Å.
  - Some of these also put counts in the **source** region (RGS2 30.72 Å +3.6σ, o2 14.6 Å +4σ), where neither raw nor smoothed background subtraction removes them. They would have looked like emission lines.
  - They are now detected iteratively (Poisson p < 10⁻⁴), excluded from the smoothing, and listed in `rgs/bkg_spikes.json`. `a3_rgs_mask.py` turns them into dead channels (bit 2) with flagged neighbours (bit 8).
  - **After masking: all pass** (global p = 0.17–0.87 at every width, all four spectra).
  - Constant-shape test (each interval's raw background vs the scaled Full shape): p = 0.04–0.83 over 28 tests, consistent with chance.
- **What this does and doesn't establish:** within the tested widths the raw background contains no structure beyond Poisson noise once hot pixels are masked, so smoothing removes noise only. It assumes the background shape is the same in all intervals; that's tested and accepted. The ~3–5% source contamination of the local background below 20 Å is untouched by smoothing.
- **Cross-checks for any final line claim:** raw local background (XSPEC W-stat) and the rgsproc model background.
- Order 1 masks: the RGS2 spikes at 27.65 and 30.72 Å are now masked; nothing near the §1 target lines was affected.
