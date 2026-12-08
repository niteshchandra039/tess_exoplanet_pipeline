# TESS Exoplanet Pipeline: review of merits and bottlenecks

*Reviewed: 9 December 2026. Code: `src/tess_pipeline` (about 10.5k lines) on branch `main` @ `3d07ed4`. Results: `output_bayesian_sector_longest_3000_draws_4_chains/` (now `runs/pilot_v1/`) (19 TFOPWG "APC" TOIs) and the PBS logs in `pbs_query/`.*

All numbers below come from `scripts/collect_results.py`, which writes them to `manuscript/tables/summary.txt`.

---

## 0. Summary

The pipeline is a well-organised, staged wrapper around standard tools: lightkurve → TLS → TIC/Gaia stellar priors → `exoplanet`/PyMC + celerite2 GP → posterior-derived planet parameters and reports. It is readable, keeps track of where each stellar parameter came from, and its Bayesian core is close to current best practice (fitting T₁₄ directly, Kipping q₁/q₂ limb darkening, NUTS with R̂/ESS/divergence checks).

It is **not yet a scientifically defensible survey instrument**:

| | Pilot run (19 APC TOIs, 3000×4 draws) |
|---|---|
| Completed / failed | 16 / 3 (1 out-of-memory, 2 killed by the wall-clock limit during sampling) |
| Strictly converged (R̂≤1.01, ESS≥400, 0 divergences) | **9 / 16** |
| Sampler failure (R̂ = 2.4 and 3.8) | 2 (TOI-1094.01, TOI-1149.01) |
| Grazing / V-shaped posteriors (b > 1 − k) | **8 / 16**, with R_p = 46–205 R⊕ at face value |
| Full, planet-like transits | 6 / 16 |
| MCMC share of wall-clock | **97 %** (median), 0.6–18.3 h per target, 50 CPU-node-hours in total |
| Blind TLS detections | 0. Every period came from the TOI catalogue. |

The three things that matter most for science:

1. **Speed and memory.** The GP + transit likelihood is evaluated on *every* 2-min cadence (up to 2×10⁵ points), and four per-cadence `Deterministic`s are stored for every draw. This causes the out-of-memory crash (`Unable to allocate 12.8 GiB for (4, 3000, 143287)`) and most of the run time. Fitting only windows around each transit, and dropping per-cadence deterministics, would make this roughly 10–100× cheaper.
2. **No false-positive vetting.** The input sample is TFOPWG *Ambiguous Planetary Candidates*, yet the pipeline runs no odd/even, secondary-eclipse, centroid or dilution test. Half the sample comes out V-shaped, and the pipeline still labels every target "Confirmed" with existence probability 1. For APCs, vetting *is* the science.
3. **Statistical labels that look right but are not.** The SDE→FAP mapping, the SDE-to-probability sigmoid and the "Confirmed" tag for archive periods are made up or circular. The SDE reported for archive targets comes from a ±0.2 % period window, so it is meaningless (median 1.4). These numbers must not go into a paper.

---

## 1. Architecture: merits

| Merit | Where | Why it matters |
|---|---|---|
| Staged session API (`TESSAnalysis.resolve_target() … save()`) | `analysis/session.py`, `analysis/stages/*` | Each stage can be re-run or inspected in a notebook, which suits students and debugging. |
| Layered configuration (args > env > TOML > defaults) with validation | `config.py` | Batch runs are reproducible, and an invalid configuration fails early. |
| Stellar-parameter provenance (VizieR TIC 8.2 → Gaia DR3 → SIMBAD, with ref and unit on every value) | `catalogs/stellar.py` | Rare in student pipelines, and needed for MNRAS-grade tables. |
| VizieR mirror fail-over | `catalogs/stellar.py:_VIZIER_MIRRORS` | Survives CDS outages on HPC nodes. |
| Local FITS cache plus offline mode | `data/download.py` | Lets the pipeline run on cluster nodes without internet. |
| Iterative multi-planet search with masking and an alias check at P×{1/3, 1/2, 1, 2, 3} | `transit/detection.py` | The right structure, though the statistics inside need work (§3). |
| Joint transit + GP likelihood (celerite2, O(N)) | `inference/gp.py`, `inference/bayesian.py` | The correct approach in principle, rather than detrend-then-fit. |
| T₁₄ parameterisation with a ρ★ prior applied as a Potential | `inference/bayesian.py:195-219` | Avoids the circular stellar-density bias (Gilbert et al. 2022). |
| Kipping (2013) q₁,q₂ limb darkening | `inference/priors.py` | Uninformative and physically bounded. |
| Convergence gate on R̂ < 1.01, ESS > 400 and divergences | `inference/diagnostics.py` | Matches Vehtari et al. (2021) recommendations. |
| Rich products: posterior NPZ, `recreate_plots.py`, HTML/PDF report, FITS LC | `io/export.py`, `io/report.py` | Figures can be rebuilt without re-sampling. |
| Unit-test scaffold (17 test modules) | `tests/` | A good base, but tests do not cover the statistical behaviour (§6). |

---

## 2. Data acquisition and preprocessing

### Bottlenecks and scientific issues

| # | Issue | Location | Impact | Fix |
|---|---|---|---|---|
| D1 | `sectors="longest"` keeps only the longest run of *consecutive sector numbers* and throws away all other sectors. TOI-1085 uses S27–39 only. | `data/download.py:303-314` | Discards most of the baseline. Period precision scales roughly as T⁻¹·⁵ and TTV sensitivity is lost. | Default to `"all"`. Make the transit-window fitting (§4) cheap enough that all sectors are affordable. |
| D2 | Only 120-s SPOC light curves. No 20-s, no 200/600/1800-s FFI (QLP, TESS-SPOC, TGLC). | `download.py` | APCs often have extra FFI-only sectors. Pre-2020 targets lose a year of data. | Accept `author ∈ {SPOC, TESS-SPOC, QLP}` and `exptime` per sector. Bin 20-s data. Pass a per-sector `texp` to the model (supersampling for 1800-s data). |
| D3 | Quality mask is hard-coded to `"hardest"`, which silently overrides `config.quality_bitmask="default"`. | `download.py:144,387` | Removes momentum-dump-adjacent cadences that often contain in-transit data, and the config option does nothing. | Use the config value. Default to `"default"`. |
| D4 | No crowding or dilution check. PDCSAP is corrected with SPOC `CROWDSAP`, but nothing reads it or propagates its uncertainty. | – | Radius bias for blended APCs. | Store `CROWDSAP`/`FLFRCSAP` per sector. Optionally fit a dilution term with a prior from TIC contamination ratios. |
| D5 | Savitzky–Golay flatten (401 cadences ≈ 13.4 h) **and then** a GP with ρ_GP ≥ 2 d. | `preprocess.py:159`; `gp.py:173-177` | Detrending twice: the GP has almost nothing left to model, while the SG filter can distort long transits (T₁₄ ≳ 6 h, e.g. TOI-1149 at 7.8 h) if the mask is wrong. | Either (a) fit the GP on the un-flattened PDCSAP flux in transit windows (preferred), or (b) use a biweight filter (`wotan`) with window ≥ 3×T₁₄ and drop the GP. |
| D6 | If the epoch is missing, the transit mask is centred on the **minimum-flux cadence of each sector**. | `preprocess.py:125` | A single outlier sets the mask, and the SG filter then eats the real transit. | Never guess the epoch. Run a quick BLS first, or skip masking. |
| D7 | Mask half-width is 0.12 P^{1/3} d, a heuristic that ignores the catalogue T₁₄. | `preprocess.py:101` | Too narrow for long-duration transits around evolved hosts (several APCs have R★ > 2 R☉). | Mask ±1.5×T₁₄ (catalogue or TLS value). |
| D8 | Hard-coded relative `data/fits` path. FITS cache lives in the CWD. | `download.py:240,394` | Breaks when the job runs from another directory, and concurrent jobs race on the same files. | Use the `TESS_PIPELINE_CACHE_DIR` the code already defines but does not use here. |
| D9 | `preprocess_old.py` is dead code shipped in the package. | `data/` | Maintenance confusion. | **Done**: moved to `archive/src/` (9 Dec 2026). |

---

## 3. Period search and detection statistics

The pilot never exercised blind detection: every APC has a catalogue period, so the code refines it in a ±min(0.01 d, 0.2 % P) window (`period.py:93`). The blind path still matters for v2 and for any manuscript claim of "independent recovery".

| # | Issue | Location | Impact |
|---|---|---|---|
| S1 | **Coarse grid of 500 log-spaced periods** for 0.5–100 d, so Δln P ≈ 1.1 %. Over a baseline T the transit phase drifts by ≈ 0.005·T between grid nodes: 7 h for 2 sectors, 1.9 d for 13 sectors, far more than a typical T₁₄ of 2–4 h. | `tls.py:161,208` | Shallow signals are smeared out in the coarse pass and never reach the fine pass. Completeness for small planets is very poor and **gets worse with more data**. |
| S2 | Broad search **decimates** to every 5th cadence (`lc[::5]`) when N > 5×10⁴. The comment says "10-min cadence", but this discards 80 % of photons instead of binning them. | `detection.py:192` | SNR drops by √5 ≈ 2.2. | 
| S3 | The SDE of the refined detection is computed on a **narrow** period window, so it is not a significance (the periodogram normalisation is set by the peak itself). Every pilot target has SDE = 1.1–2.5. Alias selection compares `max(SDE, SNR)` across these windows, mixing two statistics. | `detection.py:250-300` | Alias choice and the planet-2 thresholds (`coarse_sig < 4`, `refined_sig < 6`) are not calibrated. |
| S4 | FAP = 1 − (1 − e^{−SDE})^{N_trials}. This assumes SDE is an exponential variate with unit scale, which it is not. TLS gives an empirical SDE→FAP table (Hippke & Heller 2019: SDE 7 ≈ 1 % FAP for white noise). | `detection.py:141` | FAP and "confidence" labels are not meaningful. |
| S5 | Archive periods get `fap=0`, `confidence="Confirmed"`, `existence_probability=1`, and later `bayesian_confidence="Confirmed"`. | `detection.py:126`, `inference.py:181-186` | **Circular and misleading for APCs**, which by definition are *not* confirmed. |
| S6 | Second-planet "probability" uses a made-up sigmoid 1/(1+e^{−0.5(SDE−7)}). Because the SDE is from a narrow window (S3), every second candidate is rejected (4–29 %). | `inference.py:57` | The multi-planet branch never runs. |
| S7 | BIC uses k = 7 + 4n_p (T₁₄ and some GP/jitter terms not counted correctly) and the *maximum log-likelihood over MCMC draws*, not the MAP. | `bayesian.py:417` | Model comparison is biased. Use PSIS-LOO, or nested-sampling evidence. |
| S8 | `stellar=None` is always passed to TLS, so TLS templates ignore R★ and M★ even though the stellar stage now runs first. | `period.py:102,144,155` | Worse template match for non-solar hosts. |
| S9 | TLS internals are monkey-patched (`final_T0_fit`, `period_grid`, `MINIMUM_PERIOD_GRID_SIZE`). | `tls.py:200-240` | Fragile across TLS versions and hard to cite in a paper. |
| S10 | `period_max` is capped at baseline/3, so single- and duo-transits are never searched. | `detection.py:203` | Misses the long-period APCs where TESS is uniquely useful. |

---

## 4. Bayesian inference: the main bottleneck

### 4.1 Cost and memory (evidence from logs)

* Run time per target: median **1.65 h**, range 0.6–18.3 h. In total: **50.2 node-hours for 16 targets**. Scaling to all 481 APCs: about **1 500 node-hours**, *before* reruns.
* Run time is **not** set mainly by N. TOI-1012 (16 840 cadences) took 4.2 h with 13 divergences, while TOI-1115 (31 284 cadences) took 0.6 h. **Posterior geometry** (grazing degeneracy, frozen chains) dominates.
* Failures: TOI-1229 hit OOM when converting **4 chains × 3000 draws × 143 287 cadences** (`gp_pred`, `flux_model`, `transit_model`, `light_curve_p0`, each 12.8 GB). TOI-1192 and TOI-124 (1.6×10⁵ cadences) were killed during sampling.
* stderr shows `Numba will use object mode to run _CeleriteOp …`. The celerite2 ops therefore fall back to Python object mode under the numba backend. This is probably a large constant-factor slowdown on every gradient evaluation; benchmark it against the default C backend (`pytensor.config.mode='FAST_RUN'`).
* `pm.compute_log_likelihood` stores another (chains × draws × N) array.

### 4.2 Statistical model issues

| # | Issue | Location | Impact |
|---|---|---|---|
| B1 | **Grazing degeneracy is not controlled.** log k ~ U(ln 0.001, ln 0.5) and b ~ U(0, 1+k) let the sampler trade large k for large b in a V-shaped transit. | `priors.py:123-131` | 8/16 posteriors sit at b ≈ 1.1–1.3 and k ≈ 0.22–0.36, giving R_p = 46–205 R⊕. Some are probably EBs (which is good to flag), but others are low-SNR planets pushed there by the prior volume. |
| B2 | For n_planets > 1, ρ★ is the **mean** of per-planet densities implied by each T₁₄, and the orbit uses only that mean. Individual T₁₄ values are not constrained by the light curve. | `bayesian.py:207` | The multi-planet model is wrong (the pilot never reaches it, but v2 will). Use one ρ★ with per-planet b, or per-planet T₁₄ with an independent a/R★. |
| B3 | Circular orbits only. With a ρ★ prior and fitted T₁₄, any eccentricity shows up as ρ★ tension. | – | TOI-1085.01 has ρ_post/ρ_TIC = 0.28 (−7.2σ against the prior). That points to eccentricity, a wrong stellar classification, or a blend, and the pipeline does not flag it. Report ρ_circ/ρ★ (photo-eccentric effect, Dawson & Johnson 2012) as a product. |
| B4 | The epoch time system is mixed up in the archive-fallback path: `pl_tranmid` (BJD) is used as t₀ while the LC is in BTJD. | `period.py:115` | **TOI-1094.01**: t₀ = 2 459 360.16 with data at ~3 300 BTJD. The chains froze at their initial values (b = 0.1000, T₁₄ = 3.000 h, step size ~10⁻⁷, R̂ = 3.8) after 18.3 h. |
| B5 | Initial values ignore the detection: b₀ = 0.1, T₁₄,₀ = 3 h for every target, and only k comes from depth. | `bayesian.py:303-316` | Long tuning and bad starting basins (TOI-1149: true T₁₄ ≈ 7.8 h, R̂ = 2.4). Start from a MAP optimisation (`pmx.optimize`) seeded by the TLS T₁₄. |
| B6 | GP priors are very informative (log ρ_GP ~ N(ln 10, 0.35), truncated to [2, 100] d) and apply to *already-flattened* data. | `gp.py:170-180` | The GP is almost inert, so it adds cost without modelling anything. |
| B7 | One `mean_flux` shared by all sectors, and one jitter. | `bayesian.py:186` | Sector-to-sector offsets and noise levels differ, especially across years and cameras. |
| B8 | R★ is propagated as an independent Gaussian, while ρ★ (which uses R★ and M★) enters the fit. Correlations are lost, and r_star_err = 0 when missing. | `parameters.py:202` | Under- or over-estimated R_p errors. Use isochrone posteriors (isoclassify/MIST). |
| B9 | **Fallback stellar parameters.** The M★ fallback is labelled "Torres et al. (2010)" but uses (T_eff/5777)^1.5 R★^0.1, which is not the Torres relation and has no uncertainty. The R★ fallback is (T_eff/5772)² ± 30 %. **In the pilot, 4/16 hosts use the mass fallback (TOI-1085, 1114, 1039, 1149) and 3 also use the radius fallback**, which gives R★ = 8.6 R☉ for TOI-1039 from a Gaia T_eff of 16 900 K. | `stellar.py:150-180` | Wrong citation, invented physics, and the ρ★ prior (hence z_ρ and R_p) for those targets is unreliable. TOI-1085's R_p error excludes R★ entirely. Replace with isochrone fits (isoclassify/MIST + Gaia parallax + 2MASS). |
| B10 | T_eq is computed with a/R★ alone (zero albedo, full redistribution). Insolation S and its uncertainty are not reported. | `parameters.py` | Minor. S is what demographics studies use. |
| B11 | Convergence is reported but **not enforced**. Non-converged posteriors are written to the same tables as good ones. R̂ is also computed over 200 `lc_pred` nodes. | `diagnostics.py` | Bad numbers leak into the products. |

---

## 5. Engineering and HPC

* **Serial batch loop** (`run_multi.py`): one target at a time on a 16-core node, using 4 cores. Twelve cores sit idle. Use a PBS job array (one target per sub-job) or a `concurrent.futures` pool of 4 fits × 4 chains.
* **Skip-if-directory-exists** treats a crashed run (directory with only `plots/`) as done, which is why three targets have no outputs. Use a `DONE` sentinel written last.
* About 30 stray `*.pbs.e/o*` files, ad-hoc `run_*.py` scripts and logs were committed to the repository root. **Done**: moved to `archive/` (see `archive/README.md`).
* `io/export.py` is 1 904 lines. Split it into FITS, CSV, NPZ and report writers.
* No pinned environment (`requirements.txt` without versions). PyMC, pytensor, exoplanet and celerite2 version mismatches are the biggest reproducibility risk. Ship a `conda-lock`/`environment.yml`.

---

## 6. Testing and validation gaps

There is no **injection–recovery** test, no **comparison against confirmed planets**, and no **simulation-based calibration**. Without these an MNRAS referee will not accept completeness, false-alarm or posterior-coverage claims. The planned work is in `03_next_version_plan.md` (Phase 2).

---

## 7. What the pilot results do tell us

1. **The 6 "class P" fits are well behaved.** Three agree with the TOI-catalogue radius to within 5 % (TOI-121.01, TOI-1190.01, TOI-1085.01); TOI-1115.01 (12.7 vs 15.9 R⊕) and TOI-1179.01 (5.1 vs 8.7 R⊕) do not. The fits: TOI-121.01 (14.7 R⊕, P = 14.77 d, T_eq ≈ 910 K, ρ★ consistent at +0.8σ), TOI-1190.01 (14.7 R⊕, 8 sectors), TOI-1085.01 (15.6 R⊕), TOI-1114.01 and TOI-1115.01 (≈12.5 R⊕), and TOI-1179.01.
2. **TOI-1179.01** comes out at R_p = 5.1 ± 0.4 R⊕, P = 1.26 d, T_eq ≈ 1570 K around a K dwarf. At face value that places it *inside the hot-Neptune desert*, an interesting follow-up target. The catalogue radius is 8.7 R⊕, so the difference (b ≈ 0.89 and the dilution treatment) must be understood before making any claim.
3. **ρ★ tension is a free vetting statistic.** TOI-1085.01 at −7.2σ is the clearest case: the photometric density is about 3.6× lower than the prior. Its prior, however, uses a fallback mass and no R★ error (B9), so it needs to be confirmed with isochrone stellar parameters.
4. **Half the APCs are V-shaped**, which is what one expects from a sample enriched in EBs and blends. With proper vetting (secondary eclipse, odd/even, centroid, TRICERATOPS FPP) this becomes a **classification result**, the main scientific product of a paper on APCs.
5. Period agreement with the TOI catalogue is within 3σ for 10/16 targets, with two more at 3.0σ (TOI-121.01, TOI-1190.01). The clear outliers are the non-converged TOI-1094 (B4, +110σ), the grazing TOI-1124.01 (+6.0σ) and TOI-1039.01 (+3.5σ), and TOI-1115.01 (+9.4σ). TOI-1115.01 is worth checking against TTVs and against the TOI ephemeris age.

---

## 8. Addendum (9 Dec 2026): further defects found while validating v2

| # | Defect | Effect in v1 | Fixed in v2 |
|---|---|---|---|
| G1 | `gaia.py` read `radius_val` from `gaiadr3.gaia_source`; that column does not exist in DR3 (FLAME radii are in `astrophysical_parameters`). | The Gaia radius was **never** populated, so hosts without TIC radii fell through to the invented scaling relations (B9). | Joined `gaia_source` + `astrophysical_parameters` query. |
| G2 | Gaia `source_id` (19 digits) converted through `float`. | IDs corrupted (`1.68e+18`), so the Gaia cross-match could not be traced. | IDs kept as exact integers; checked against the TIC's Gaia DR2 ID. |
| G3 | The Gaia archive cannot return some FLAME columns (`radius_flame_upper`, `age_flame`) for some fields (HTTP 500), and synchronous queries time out (HTTP 408). | Whole Gaia query lost. | Asynchronous jobs with retries; split queries; failing columns dropped one at a time. |
| G4 | VizieR "mirror" fail-over used invalid server names through a global config that astroquery rejects. | Every mirror failed; only the primary was really tried. | Valid mirror names passed per query (`vizier_server=`), all TIC columns requested (`"**"`), MAST TIC as a final fallback. |
| G5 | MAST downloads had no retry. | A dropped connection failed the whole target. | Four attempts with back-off. |
| G6 | PyTensor 3 defaults to the numba backend and celerite2 ops run in object mode. | Not the main cost: numba measured 7.7 ms per gradient against 11 ms for CVM, at N ≈ 9000. The real cost is the number of leapfrog steps. | Dense mass-matrix adaptation (about 16 per cent fewer steps); GP time-scale prior tied to the window length (being tested). |
