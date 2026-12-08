# Pipeline v2: implementation plan

**Goal.** Analyse all 481 APCs (and a ~100-object control sample) with converged, calibrated posteriors and vetting statistics, in **≤ 0.25 node-hours per target** (v1: 1.65 h median, 18 h worst case), with **zero silent failures**.

## Implementation status (9 December 2026)

| Item | Status | Where |
|---|---|---|
| B4 BJD/BTJD epochs | **done**: converted on ingestion; fallback uses the catalogue ephemeris, never the min-flux point | `utils/timeconv.py`, `catalogs/nasa_archive.py`, `analysis/stages/period.py` |
| B9 invented stellar parameters | **done**: removed; isochrone (isoclassify) → TIC → Gaia FLAME → SIMBAD, with a `stellar_quality` flag | `catalogs/stellar.py`, `catalogs/isochrone.py` |
| Gaia DR3 | **done**: FLAME join (v1 never read a Gaia radius), T_mag-matched counterpart, RUWE/NSS/multi-peak, neighbours | `catalogs/gaia.py` |
| S2–S6 search statistics | **done**: binning, TLS optimal grid ×3, TLS FAP for broad search only, SDE ≥ 9 for all blind signals, aliases by SNR, no "Confirmed" labels | `transit/tls.py`, `transit/detection.py` |
| D3, D6–D8 preprocessing | **done**: quality mask from config, no epoch guessing, ±1.5 T14 masks, window ≥ 3 T14, FITS cache dir from env | `data/preprocess.py`, `data/download.py` |
| Phase 2 performance | **done in code**: transit windows, no per-cadence deterministics (recomputed for 200 draws), staged MAP, dense mass matrix, job array, `DONE.json`. Benchmark pending. | `data/windows.py`, `inference/transit_model.py`, `run_apc.py`, `pbs_query/run_apc_array.pbs` |
| Phase 3 model | **done**: GP on un-flattened PDCSAP, per-sector offset/jitter, shared ρ★ for multi-planet (B2), optional eccentricity, texp supersampling, split-normal R★ | `inference/transit_model.py`, `transit/parameters.py` |
| Phase 4 vetting | **partly done**: odd/even, secondary vs planetary maximum, Pr(grazing), light-curve-only z_ρ, Gaia binarity and blends, rule-based disposition. **Open**: centroids/TPF, TRICERATOPS, calibrated classifier. | `vetting/` |
| Figures | **done**: shared MNRAS style (validated palette), per-target transit/vetting/corner/overview figures, paper figures | `visualization/style.py`, `visualization/publication.py`, `scripts/make_paper_figures.py` |
| Phase 5 validation | **open**: injection–recovery, SBC, control samples | – |
| Grazing reparameterisation | **open**: currently Pr(grazing) plus a full-transit-conditioned radius | – |

Issue IDs (D1, S3, B4, …) refer to `01_pipeline_review.md`. Phases are ordered by dependency. Within a phase, tasks can run in parallel.

---

## Phase 0: Repository hygiene (≈ 3 days)

| Task | Done when |
|---|---|
| ~~Move obsolete `run_*.py`, `*.pbs*`, `*.e*/*.o*` and old PBS logs out of the root~~ **Done 9 Dec 2026** → `archive/` | Repository root holds only package, docs, tests, scripts, manuscript, current run driver |
| ~~Remove `data/preprocess_old.py`~~ (archived); split `io/export.py` (1 904 lines) into `export_{fits,csv,npz}.py` + `report.py` | No module over ~600 lines |
| Pin the environment: `environment.yml` + `conda-lock` with exact PyMC/pytensor/exoplanet/celerite2 versions | Fresh install reproduces the pilot posterior for one target to within MC error |
| Add `ruff` + `pytest` CI (GitHub Actions; network-free tests with fixture FITS) | CI green on `main` |
| Write a `DONE.json` sentinel *last* in `save()`; the batch runner skips only on the sentinel | Crashed targets are retried automatically |

---

## Phase 1: Correctness fixes (≈ 1–2 weeks). Rerun the pilot after this phase.

| ID | Change | Files | Test |
|---|---|---|---|
| B4 | Normalise every epoch to BTJD at ingestion (`catalogs/nasa_archive.py`); assert `abs(t0 - median(time)) < 1e4` before building the model | `nasa_archive.py`, `period.py:115`, `bayesian.py` | unit test with BJD input; TOI-1094 converges |
| B9 | Remove the made-up M★ relation and the T_eff² R★ fallback. Stellar parameters come from TIC (with errors) or from an isochrone fit (`isoclassify` or MIST via `isochrones`) using Gaia parallax + 2MASS + T_eff. Missing values mean a **flag**, not a guess. | `catalogs/stellar.py`, new `catalogs/isochrone.py` | TOI-1085/1114/1039 get R★, M★ with errors |
| S5, S6, B11 | Delete "Confirmed" labels, the SDE sigmoid and FAP=0 for archive periods. Disposition fields become `null` until Phase 4. Non-converged fits are written with `converged=false`, and tables exclude them by default. | `detection.py`, `inference.py`, `export.py` | grep finds no "Confirmed" in outputs |
| D3 | Honour `config.quality_bitmask` (default `"default"`) | `download.py:144,387` | config round-trip test |
| D6, D7 | Never guess the epoch from the minimum flux. Mask ±1.5 T₁₄ using catalogue/TLS T₁₄. | `preprocess.py` | injected long transit survives flattening |
| D8 | Use the cache dir from env/config, not CWD-relative `data/fits` | `download.py` | two concurrent jobs do not collide |
| B2 | Multi-planet model: one shared ρ★ and per-planet (P, t₀, k, b). Drop per-planet T₁₄, *or* use per-planet T₁₄ with independent a/R★ and no shared ρ★. | `bayesian.py:195-219` | 2-planet injection recovers both T₁₄ |
| S7 | Replace BIC with PSIS-LOO (`az.compare`) on the transit-window likelihood | `bayesian.py`, `inference.py` | – |

**Milestone M1:** pilot rerun gives 19/19 completed, ≥ 17 converged.

---

## Phase 2: Performance (≈ 2 weeks). The biggest win.

| Change | Expected gain | Notes |
|---|---|---|
| **Transit-window likelihood**: keep cadences within ±2 T₁₄ (or ±3 T₁₄ + 0.5 d for GP context) of every predicted transit, per sector, before building the model | N drops by P/(4T₁₄) ≈ 4–100× | The GP then models local variability. Store window indices for plotting. |
| **Remove per-cadence `Deterministic`s** (`gp_pred`, `flux_model`, `transit_model`, `light_curve_p*`) from the sampled graph; compute model curves after sampling from ~200 thinned draws | Memory goes from O(chains·draws·N) to O(N); fixes the 12.8 GB OOM | `pm.compute_log_likelihood` only when LOO is requested, on the windowed data |
| **MAP initialisation** (`pymc_ext.optimize` / `pm.find_MAP`) seeded with TLS T₁₄, depth and b = 0.5; start chains from jittered MAP | Shorter tuning, no stuck chains (TOI-1094, 1149) | Use `tune=1500, draws=1500` once warm-started |
| **Backend check**: eliminate the `Numba will use object mode … _CeleriteOp` path (pin `pytensor` linker to C, or a celerite2 build with numba support); benchmark gradient time | Probably several × per gradient | Add a 10-s micro-benchmark to CI |
| **All sectors** (`sectors="all"` default) | Better P, t₀; TTVs possible | Affordable only after windowing |
| **Parallel batch**: PBS job array (one target per sub-job, 4 cores each) or a 4-target pool per 16-core node | 4× throughput per node | Per-target logs in `runs/<tic>/` |
| Thin saved posteriors to ≤ 4 000 draws in NPZ; ArviZ NetCDF for the full trace | Smaller outputs | – |

**Milestone M2:** pilot at ≤ 0.25 node-h per target (median), no OOM, 481 targets ≈ 120 node-h.

---

## Phase 3: Physical model upgrades (≈ 2–3 weeks)

| Change | Why |
|---|---|
| **Fit raw PDCSAP flux in windows with a GP**, with no Savitzky–Golay pre-flattening (D5, B6). Loosen GP priors (ρ_GP ~ log-U(0.1 d, 30 d), σ_GP log-U). | Removes double detrending and the risk of distorting long transits. The GP becomes meaningful. |
| Per-sector mean offset and per-sector jitter (B7) | Sector-to-sector systematics |
| **Grazing-safe parameterisation**: sample depth δ, T₁₄, and T₁₂/T₁₄ (or use Gilbert et al. 2022's umbrella sampling); report Pr(b < 1 − k) (B1) | Removes the prior-driven inflated radii. Gives honest grazing probabilities. |
| Optional eccentric orbit: (√e cos ω, √e sin ω) with a Beta(0.867, 3.03) prior (Kipping 2013 MNRAS 434, L51) and the ρ★ prior | Turns z_ρ tension into an e posterior |
| Dilution term with prior from the SPOC CROWDSAP uncertainty or Gaia neighbours (D4) | Unbiased radii for blended APCs |
| `texp` supersampling per sector (20 s / 120 s / 200 s / 600 s / 1800 s) and FFI ingestion (QLP, TESS-SPOC) (D2) | More sectors for more APCs |
| Correlated stellar-parameter propagation: draw (R★, M★) jointly from isochrone posterior samples (B8) | Correct R_p and a errors |
| Insolation S, T_eq with albedo range, and an R_p–P desert flag in the outputs (B10) | Demographics-ready |

---

## Phase 4: Vetting module (≈ 3 weeks). Needed for the science.

New subpackage `tess_pipeline/vetting/`:

| Module | Statistic | Source |
|---|---|---|
| `oddeven.py` | Δk(odd − even)/σ from a joint fit with separate k | light curve |
| `secondary.py` | occultation depth and 3σ upper limit at phase 0.5 (and free phase if eccentric); compared with the planetary maximum | light curve |
| `centroid.py` | in/out-of-transit difference-image centroid offset (arcsec, σ) | TPFs (`lightkurve.search_targetpixelfile`) |
| `neighbours.py` | Gaia DR3 sources within 2.5 px; required eclipse depth for each to mimic the signal | Gaia DR3 |
| `binarity.py` | RUWE, NSS flags, RV-error excess | Gaia DR3 |
| `fpp.py` | TRICERATOPS FPP/NFPP wrapper | TPF + Gaia |
| `shape.py` | Pr(b > 1 − k), z_ρ, T₁₂/T₁₄ | posterior |
| `classify.py` | calibrated planet / EB / BEB / undetermined probabilities | trained on TFOPWG CP/KP vs FP dispositions |

Each statistic gets a unit test with a synthetic EB and a synthetic planet.

---

## Phase 5: Validation (≈ 2–3 weeks, can overlap with Phase 4)

1. **Injection–recovery.** Inject batman/exoplanet transits (grid in P, R_p, b, and host T_mag) into the out-of-transit light curves of 50 APC hosts. Measure recovery rate and parameter bias (R_p, b, ρ★) against SNR and b. Produces the completeness figure.
2. **Simulation-based calibration** (Talts et al. 2018) of the transit + GP model, about 200 simulated datasets. Rank histograms must be flat for k, b, T₁₄ and ρ★. Run it separately for grazing and non-grazing truths.
3. **Control samples.** Run 50 confirmed hot or warm Jupiters (expect class P, |z_ρ| < 3) and 50 TESS EBs from Prša et al. (2022) (expect class G or vetting failures). The outcome sets the classification thresholds and becomes a figure in Paper I.
4. **Literature cross-check.** Compare the confirmed-planet control sample with published R_p, b, a/R★. Report median offsets.

**Milestone M3:** validation figures produced; thresholds frozen; Paper I can be finalised.

---

## Phase 6: Detection rework (≈ 2 weeks; needed only for blind-search claims)

| ID | Change |
|---|---|
| S1 | Replace the 500-point coarse grid with the Ofir (2014) optimal frequency grid (TLS's own `period_grid` with `oversampling_factor ≥ 3`) |
| S2 | **Bin** to 10 min (`lc.bin(time_bin_size=10 min)`) instead of decimating `[::5]` |
| S3, S4 | Keep the **broad-search** SDE as the significance; calibrate SDE→FAP per target by injection into scrambled or inverted light curves; use the narrow search only to refine P |
| S8 | Pass stellar R★, M★ to TLS |
| S9 | Remove TLS monkey-patches; upstream the faster T₀ fit if needed |
| S10 | Single- and duo-transit search (box search on individual events + period-alias enumeration) |

---

## Phase 7: Production run and Paper II (≈ 3–4 weeks)

* Run v2 on 481 APCs + control samples (≈ 150–250 node-h including reruns).
* Write `scripts/collect_results.py` v2 (vetting columns), figures, catalogue in machine-readable form (CSV + FITS) with a Zenodo DOI.
* Paper I: finalise with the v2 pilot, validation and control samples (the current draft in `manuscript/` already has the structure).
* Paper II: the full catalogue.

---

## Indicative timeline (one student plus a supervisor, part-time)

| Weeks | Phase | Output |
|---|---|---|
| 1 | 0 + start of 1 | clean repository, pinned environment, CI |
| 2–3 | 1 | M1: corrected pilot rerun |
| 4–5 | 2 | M2: about 10× faster, all sectors |
| 6–8 | 3 | v2 model |
| 8–11 | 4 + 5 | vetting, validation, M3 |
| 12 | – | Paper I submission |
| 12–14 | 6 (optional) | blind-search capability |
| 14–18 | 7 | full APC run, Paper II draft |

## Definition of done for v2

- [ ] 19/19 pilot targets complete; ≥ 95 % of all targets converge (R̂ ≤ 1.01, ESS ≥ 400, divergences < 0.1 %)
- [ ] Median ≤ 0.25 node-h per target; no target over 4 h
- [ ] No fallback stellar parameters without an explicit flag
- [ ] SBC rank histograms flat; injection–recovery bias < 1σ for SNR > 15
- [ ] Every table and figure in both papers regenerated by one command from the raw outputs
