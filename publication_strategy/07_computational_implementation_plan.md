# 07 — Computational implementation plan

*31 December 2026. Retain what is scientifically sound; change only what the research plan
(doc 06) requires. No code has been changed for this plan; every item below needs your approval
before implementation.*

## 0. Prerequisites (blocking)

| # | Task | Why | Effort |
|---|---|---|---|
| P0.1 | Commit the 17 uncommitted local files (k bound, FP masking, duplicate guard, post-mortem text, tests) and synchronise the cluster copy | The cluster copy at `7ef6b4f` still has the duplicate-signal defect that invalidated the first v2 run | 0.5 d |
| P0.2 | `pip install -e .` in `exo_model`; drop the `PYTHONPATH=src` requirement from batch scripts | First v2 attempt failed on import | 0.5 d |
| P0.3 | Pin the environment (conda lock / `environment.yml` with exact versions); fix `requirements.txt` (ArviZ ≥ 1, PyMC 6) | SCI-013 | 1 d |
| P0.4 | Write git hash, dependency versions, TOI-table version and priors into every `*_metadata.json` | Provenance | 0.5 d |
| P0.5 | Progress logging for the sampler in batch mode (draw counts with timestamps to the log) | A healthy run looked stuck | 0.5 d |
| P0.6 | Count 2-min SPOC availability for APC, CP, KP, FP (MAST metadata query; no light-curve download) | The only APC-specific study found 2-min data for 268 of 373 APCs (~72 per cent); the analysable sample may be ~340, not 480 | 0.5 d (needs your OK for MAST queries) |

## 1. Keep as is (verified sound)
`transit/parameters.py` (derived quantities), `inference/transit_model.py` model structure (after
P1 fixes), `data/windows.py`, `vetting/lightcurve_tests.py` occultation test (local-baseline
version), `vetting/shape.py` grazing statistics and density reweighting, `catalogs/gaia.py`
matching and magnitude relation, the TLS refinement with the duration guard, `scripts/collect_results.py`
per-TOI matching, the audit and regression tests.

## 2. Modify

| Module | Change | Plan item |
|---|---|---|
| `inference/transit_model.py`, `vetting/shape.py` | Fix SCI-004 split-normal normalisation (model and reweighting together); remove the xfail | 2.3 |
| `inference/transit_model.py` | Eccentric option with photoeccentric priors used for the density diagnostic; ESS_tail and divergence-fraction checks (SCI-012) | 2.3, 2.2 |
| `vetting/lightcurve_tests.py` | Odd/even with red-noise inflation (event-to-event scatter, as already done for the occultation; SCI-007); odd/even also at 2P | 2.4, B |
| `vetting/gaia_checks.py` | Graded binarity: RUWE relative to sky-dependent threshold (Castro-Ginard et al. 2024 tools, GaiaUnlimited), `ipd_frac_multi_peak`, NSS cross-match; keep numbers, not flags | 2.4 |
| `catalogs/stellar.py` | Single-source stellar parameters per target with systematic floors; parse TIC [M/H]; isoclassify when the grid is installed (SCI-008) | 2.3 |
| `analysis/stages/period.py` | Handle P < 0.5 d and period-less APCs explicitly (SCI-010); `--no-blind-search` flag for calibration runs | 2.1 |
| `vetting/disposition.py` | Keep the rule chain only as a descriptive label; the scientific output becomes the calibrated probability | 2.4 |
| `run_apc.py`, `pbs_query/*.pbs` | Generic target lists (APC / CP / KP / FP samples from one CSV with a `sample` column); per-target timing summary | 2.1 |

## 3. New modules and scripts

| New | Purpose | Output |
|---|---|---|
| `scripts/build_samples.py` | Select labelled CP/KP and FP samples matched to the APC distribution (frozen table; documented random seed) | `samples/apc.csv`, `samples/planets_matched.csv`, `samples/fp_matched.csv` |
| `catalogs/dv_reports.py` | Fetch SPOC DV summary metrics (difference-image centroid offsets and significances) per TOI | columns in metadata |
| `catalogs/gaia_nss.py` | Gaia DR3 NSS and IPD columns for host and neighbours | columns in metadata |
| `scripts/collect_diagnostics.py` | One row per TOI with all diagnostics and their uncertainties, QC flags, sample label | `diagnostics.parquet` |
| `inference/population.py` | Bayesian logistic regression with label noise + APC mixture for f_pl (PyMC), prior-shift per-object probabilities | posterior of f_pl, per-TOI P(planet) |
| `validation/mixture_injection.py` | Resampling test: fake APC-like samples with known f_pl | recovery plot, power analysis |
| `validation/lc_injection.py` | Injection of planets / EBs at 2P / diluted EBs into real quiet light curves; full pipeline run | completeness/reliability per diagnostic |
| `validation/grazing_prior.py` | Prior-predictive Pr(grazing) per target (sample the prior through the same model) | direction D results |
| `validation/external_compare.py` | Cross-match with TRICERATOPS (run locally), ExoMiner++ catalogue, Triple-9, Prša EBs, LATTE-preprint list | comparison tables |
| `scripts/make_figures.py` | All manuscript figures from `diagnostics.parquet` and posteriors | `manuscript/figures/*` |

## 4. Additional software
Existing stack (PyMC 6, exoplanet, celerite2, lightkurve, astroquery, ArviZ ≥ 1). New: `triceratops`
(for comparison runs), GaiaUnlimited (RUWE thresholds) **[verify package name and licence before
adding]**, `pyarrow`. Optional: `isoclassify` grid files (download ~ several GB; needs your OK).

## 5. Compute budget (to be confirmed by the timing pilot)
* Per target observed so far (TOI-1179.01, 7 sectors, P = 1.26 d): search ≈ 17–20 min, MAP + start
  dispersion ≈ 8 min, NUTS not completed. Fit windows contained 55 600 cadences (48 per cent of the
  data) because the ±0.3 d minimum window covers half of a 1.26-d orbit.
* Options to cut cost: skip the blind search for calibration samples (catalogue ephemerides only);
  cap windows at ±2 T14 for P < 2 d; science mode (4 × 1500) only for APCs, quick mode for a
  robustness subset.
* Planning estimate 2–6 h × 4 cores per target → 1100 targets ≈ 9–26 k core-hours. **Go/no-go at
  the timing pilot** (doc 11).

## 6. Testing and validation procedures
* Every change ships with a regression test (current suite 88 passing locally).
* Freeze code (git tag) before running the APC mixture; the tag goes into the paper.
* CI (GitHub Actions) for the fast test suite; slow tests (`RUN_SLOW=1`) run on the cluster.
* Reproduce the descriptive statistics of doc 05 §0 with:
  ```python
  import pandas as pd
  t = pd.read_csv("data/TOI_2026.06.28_09.42.00.csv", comment="#", low_memory=False)
  t["usp_giant"] = (t.pl_orbper < 1) & (t.pl_rade > 8)
  print(t.groupby("tfopwg_disp").agg(N=("toi", "size"), usp_giant=("usp_giant", "mean")))
  ```

## 7. Expected outputs per stage
| Stage | Output |
|---|---|
| Prerequisites | tagged, synchronised, pinned code; 2-min availability counts |
| Timing pilot (10 targets) | per-stage timings, convergence statistics → compute decision |
| Calibration runs | posteriors + diagnostics for matched CP/KP and FP |
| Classifier + validation | calibration diagrams, AUC vs S/N, mixture-recovery test, frozen model |
| APC runs | posteriors + diagnostics for all analysable APCs |
| Population inference | f_pl posterior (overall, by bin), per-object P(planet) |
| Robustness | shifts of f_pl under each systematic variation |
