# Session log: pipeline review, v2 science upgrade, MNRAS manuscript

*Session of 9 December 2026. Use this file as the starting point for a new session.*
*Repository state: `main` @ `e99fad8` ("previous_multi_run") plus an uncommitted second cleanup (see §11).*

---

## 1. What the project is (as now scoped)

A homogeneous Bayesian re-analysis of the **481 TESS TOIs with TFOPWG disposition
"APC" (Ambiguous Planetary Candidate)** (`apc_list/APC_list.csv`, from the NASA
Exoplanet Archive TOI table of 2026-06-28 in `data/`). The goal is a paper on the
whole APC sample: which APCs are planet-like, which are eclipsing binaries or
blends, and why they were ambiguous. Gaia DR3 is used wherever it helps.

**Paper title (chosen by the user):** *Ambiguous no more? A Bayesian re-analysis
of TESS Ambiguous Planetary Candidates.* Running title: *Bayesian re-analysis of
TESS APCs.*

---

## 2. Decisions the user made

| Topic | Decision |
|---|---|
| Paper scope | The APC sample is the paper (not a pipeline paper with a case study). |
| Gaia | Use Gaia DR3 wherever applicable. |
| Title | "Ambiguous no more?" (short version above). |
| Stellar parameters | **Isochrone fitting** (isoclassify grid mode). |
| Isochrone grids | **The user will provide** `mesa.h5` and `bcgrid.h5` (and optionally mwdust maps). Until then, catalogue fallback with a quality flag. |
| Detrending | **GP on raw (un-flattened) PDCSAP in transit windows.** Savitzky–Golay flattening is kept only for the TLS search and the secondary-eclipse test. |
| Environment | Use the existing conda env **`exo_model`**. |
| Plots | Publication quality, inspired by `ChenLiu-1996/figures4papers` and `regmachado/templots` (ideas only; no code copied: the licences are CC BY-NC 4.0 and GPL-3.0). |
| Validation data | Allowed: download SPOC light curves and run Gaia/TIC queries for TOI-1179.01, TOI-121.01, TOI-1060.01. |
| Folder layout | Manuscript in its own folder (`manuscript/`), MNRAS formatting; obsolete files archived, not deleted. |
| Worktrees | **No worktrees: everything happens in the project folder.** Start new sessions with worktree isolation off. |

---

## 3. What was done (chronological)

1. **Pipeline review** (as a computational astrophysicist): `docs/review/01_pipeline_review.md`,
   covering merits, bottlenecks with file:line references, and pilot-run evidence,
   plus an addendum of defects found during validation.
2. **Science ideas:** `docs/review/02_science_ideas.md`.
3. **v2 plan** with an implementation-status table: `docs/review/03_next_version_plan.md`.
4. **Repository cleanup:** obsolete scripts, logs, notebooks and reports moved to `archive/`
   (see `archive/README.md`). Later: v1 pilot outputs and logs moved to `runs/pilot_v1/`;
   untracked old runs and `logs/` moved to `archive/old_runs/` (git-ignored); 77 stray
   FITS files flattened from `data/fits/mastDownload/` into `data/fits/`.
5. **Manuscript** (`manuscript/`, MNRAS v3.2 class bundled), rescoped to the APC sample.
6. **v2 pipeline code** (details in §5), tests, batch driver, PBS job array.
7. **Plot style and paper figures** rebuilt (palette validated for colour-vision deficiency).
8. **Validation** on synthetic data (model correct, but slow) and on real data
   (catalogue/Gaia stages verified for TOI-1179; the full fit is not yet done).

Commits: `894e621` (all review, manuscript and v2 work, committed by the user), `19f51e5` (cleanup).

---

## 4. Key results from the v1 pilot (`runs/pilot_v1/`, 19 APCs)

Numbers are in `manuscript/tables/summary.txt` (from `scripts/collect_results.py`).

- 16/19 runs completed: 1 out of memory (storing a 4×3000×143 287 array), 2 killed by the 48-h limit or terminated.
- 14/16 meet R̂ ≤ 1.01 and ESS ≥ 400; 9/16 also have 0 divergences.
- **8/16 posteriors are grazing/V-shaped** (b > 1 − k) with implied R_p = 46–205 R⊕, far above the geometric expectation of about 10–20 per cent. This is the EB/blend signature of APCs.
- 6 planet-like: TOI-121.01, 1190.01, 1085.01, 1114.01, 1115.01, 1179.01.
- **TOI-1179.01**: R_p ≈ 5.1 R⊕, P = 1.26 d, K dwarf, so it sits in the hot-Neptune desert. This is the priority candidate.
- **TOI-1085.01**: density 3.6× below the prior (z_ρ = −7.2), but that prior used the invented mass, so it must be redone with v2.
- Cost: MCMC is 97 per cent of the run time; median 1.65 h per target; 50 node-hours in total.
- v1 bugs found: BJD/BTJD epoch mix-up (TOI-1094 frozen 18 h); invented M★/R★ scaling relations
  (falsely labelled "Torres 2010"); Gaia radius never read (wrong column); fake "Confirmed" labels and FAP;
  a 500-point coarse TLS grid; decimation `[::5]`; double detrending; only the "longest" run of sectors.

---

## 5. v2 code: where everything is

| Area | Files | Notes |
|---|---|---|
| Time systems | `src/tess_pipeline/utils/timeconv.py` | `to_btjd`, `shift_epoch_near`; archive epochs converted on ingestion |
| Gaia DR3 | `catalogs/gaia.py` | gaia_source + astrophysical_parameters (FLAME); target matched on T_mag (Stassun 2019); RUWE/NSS/multi-peak; neighbours within 63″; async ADQL with retries; columns that fail are dropped one at a time; exact `source_id` |
| Isochrones | `catalogs/isochrone.py` | isoclassify grid mode, `$ISOCLASSIFY` (default `~/.isoclassify`); mwdust optional (otherwise extinction is fitted from colours); density units detected automatically |
| Stellar merge | `catalogs/stellar.py`, `analysis/stages/stellar.py` | isochrone → TIC v8.2 (VizieR, valid mirrors, `"**"` columns, MAST fallback) → Gaia FLAME → SIMBAD; `stellar_quality` ∈ {isochrone, catalog, partial, missing}; **no invented values** |
| Ephemerides | `catalogs/nasa_archive.py`, `analysis/stages/period.py` | TOI duration/depth carried; failed refinement falls back to the catalogue ephemeris, never the min-flux epoch |
| Search | `transit/tls.py`, `transit/detection.py` | TLS optimal grid (osf 3), 10-min binning, TLS FAP (broad search only), SDE ≥ 9 threshold, aliases chosen by SNR |
| Preprocess | `data/preprocess.py`, `data/download.py` | ±1.5 T14 masks for all catalogue signals, window ≥ 3 T14, configurable quality bitmask, `$TESS_PIPELINE_FITS_DIR`, download retries |
| Fit data | `data/windows.py` | per-sector normalised PDCSAP, upward-only clipping, windows ±max(3 T14, 0.3 d) |
| Model | `inference/transit_model.py` | transit + SHO GP; per-sector offset and jitter; 1 planet: T14 sampled plus a split-normal ρ★ prior; ≥2 planets: shared ρ★; optional eccentricity (Kipping Beta prior); texp supersampling; staged MAP; NUTS `adapt_full`; curves recomputed from 200 thinned draws (no per-cadence storage); `gp_prior="window"` ties the GP time-scale prior to the window length |
| Stage wiring | `analysis/stages/inference.py`, `analysis/session.py` | run order: target → archive → TIC → Gaia → stellar → load → preprocess → search → fit → derive → convergence → **vet** → figures |
| Derived | `transit/parameters.py` | split-normal R★, insolation, p_grazing, eccentricity |
| Vetting | `src/tess_pipeline/vetting/` | odd/even (template amplitude), secondary-eclipse scan against the planetary maximum, Pr(grazing) plus full-transit radius, z_ρ with the prior divided out by importance reweighting, Gaia binarity, blend required-depth; rule-based **provisional** disposition (PLANET-LIKE / V-SHAPED / EB-LIKE / BLEND-POSSIBLE / UNDETERMINED) |
| Plots | `visualization/style.py`, `visualization/publication.py`, `analysis/stages/visualization.py` | MNRAS style (STIX 8 pt, 3.32/6.97 in), validated palette `#2A62B0 #B64342 #008B9E #C08A1E #8A4A8F #3C8D5A`, marker shapes as a second encoding; per-target transit fit / light-curve model / vetting / corner, saved as PDF and PNG |
| Export/results | `results.py`, `io/export.py` | new `gaia`, `vetting` fields; v2 arrays saved with the `fit_` prefix |
| Config | `config.py`, `constants.py` | `sde_threshold`, `window_t14`, `window_min_days`, `eccentric`, `ppc_draws`, `vetting`, `stellar_method` (auto/isochrone/catalog) |
| Batch | `run_apc.py`, `pbs_query/run_apc_array.pbs` | modes test/quick/science; `DONE.json`/`FAILED.json`; per-target `run.log`; job array (`qsub -J 0-480`) |
| Paper data | `scripts/collect_results.py`, `scripts/make_paper_figures.py` | default run dir `runs/pilot_v1`; reads v1 and v2 outputs |
| Tests | `tests/test_v2_science.py` (21 tests), `tests/test_v2_model_slow.py` (`RUN_SLOW=1`) | full suite: 62 passed, 1 skipped |

---

## 6. Environment (important)

```bash
conda activate exo_model
export PYTHONNOUSERSITE=1      # ~/.local has NumPy 2.5.4, which breaks numba/TLS
```
- Installed into `exo_model` this session: `pandas`, `scikit-learn`, `threadpoolctl`.
- Stack: PyMC 6.0.1, PyTensor 3.0.7, ArviZ 1.2 (returns **xarray DataTree**, not InferenceData), exoplanet 0.6, celerite2 0.3.2, lightkurve 2.6, isoclassify 1.4, corner 2.2.3.
- PyTensor numba backend (default) is faster than CVM here: 7.7 ms vs 11 ms per gradient at N ≈ 9000.
- Run tests: `PYTHONNOUSERSITE=1 PYTHONPATH=src python -m pytest -q`
- Build paper: `cd manuscript && make` (no latexmk on this machine; the Makefile falls back to pdflatex/bibtex).

---

## 7. Validation status

- **Synthetic injection** (2 sectors, k = 0.09, b = 0.35, ρ = 1.2): recovered k = 0.0899 ± 0.0006,
  b = 0.33 ± 0.05, ρ = 1.24 ± 0.06, 0 divergences. The model is correct.
- **But it is slow:** about 400 leapfrog steps per iteration (dense 397, diagonal 472), versus about 40 in v1.
  Hypothesis: GP σ–ρ degeneracy in short windows. The `gp_prior="window"` fix is implemented, **but its test run
  was interrupted when the worktree was recycled; rerun it** (see §8).
- **Real data, TOI-1179 (TIC 148914726):** TIC (R = 0.775 ± 0.037, M = 0.81 ± 0.08), Gaia DR3 match
  1680911012650126848 (sep 0.007″, T_Gaia 10.139 vs T_TIC 10.131, RUWE 1.03, FLAME R = 0.775), 6 neighbours.
  Download/search/fit **not yet completed** (MAST dropped connections; retries now added).
  Available SPOC 2-min sectors: TOI-1179 [14, 15, 21, 22, 41, 48, 75]; TOI-121 [1, 28, 68, 95, 105, 106];
  TOI-1060 [13, 27, 67, 104, 105].

---

## 8. Next steps (in order)

1. **Rerun the GP-prior speed test** on synthetic data (compare mean `n_steps` with 397):
   adapt `tests/test_v2_model_slow.py` or the snippet in §9. If still slow, try `target_accept=0.9`
   and a longer tune (1500), or sample ln ρ★ plus b instead of T14.
2. **Real-data end-to-end:** `python run_apc.py --tic 148914726 207081058 101230735 --mode quick --out runs/v2_check`.
   Inspect `runs/v2_check/TIC */plots/` and `*_metadata.json` (vetting block).
3. **Provide the isochrone grids** (`mesa.h5`, `bcgrid.h5`) in `$ISOCLASSIFY`; then check `stellar_quality=isochrone`.
4. Pilot rerun with v2 on the cluster (`qsub -J 0-18 pbs_query/run_apc_array.pbs`), then the full 481.
5. Regenerate tables and figures from the v2 run; fill the `\todo` markers in `manuscript/sections/04_results.tex` etc. (`make check` lists them).
6. Still open (see the plan): pixel-level vetting (TPF centroids, TRICERATOPS), a calibrated classifier
   (trained on TFOPWG CP/KP vs FP), injection–recovery, simulation-based calibration, control samples,
   a grazing reparameterisation, FFI/20-s data, ADS-verified bibliography (`VERIFY` entries).

---

## 9. Handy snippets

Synthetic speed test (about 10–40 min):
```python
import numpy as np, exoplanet as xo
from tess_pipeline.data.windows import FitData, window_mask
from tess_pipeline.inference.transit_model import run_transit_fit
# build t, flux (two sectors, P=3.2, k=0.09, b=0.35, rho=1.2, 0.4 ppt sinusoid at 2.7 d, 0.8 ppt noise)
# as in tests/test_v2_model_slow.py, then:
idata, out = run_transit_fit(data, eph, {"rho_star": 1.25, "rho_star_err": 0.15},
                             chains=2, draws=300, tune=300, ppc_draws=40, cores=2,
                             nuts_init="adapt_full", gp_prior="window")
print(float(idata.sample_stats["n_steps"].values.mean()))
```

Paper outputs:
```bash
python scripts/collect_results.py --run-dir runs/pilot_v1
PYTHONNOUSERSITE=1 python scripts/make_paper_figures.py --run-dir runs/pilot_v1
cd manuscript && make && make check
```

---

## 10. Known caveats

- The disposition rules are **uncalibrated**; the paper says so explicitly.
- The TIC contamination ratio is not yet parsed from VizieR (column-name issue); it is not used in the fits.
- The Gaia archive can return HTTP 500 for particular FLAME columns in some fields; this is handled, but those values are then missing.
- v1 per-target plots in `runs/pilot_v1/TIC */plots/` use the old style; only paper figures and v2 per-target figures use the new style.

---

## 11. Update: second cleanup (9 Dec 2026, after commit `e99fad8`)

- Commit `e99fad8` re-added cluster results under the old path `output_bayesian_sector_longest_3000_draws_4_chains/`.
  They are now merged into `runs/pilot_v1/`:
  4 new targets (TIC 233120979, 236714379, 236815160, 277507814); TIC 29831208 (TOI-124, failed before) is now a
  complete run that replaces the old plots-only folder; TIC 381979901 gains a helper script.
- Complete cluster logs `run_multi_APC_2026-09-25_22-18-32.{out,err}` replace the truncated copies in
  `runs/pilot_v1/logs/`; `run_multi_APC.{o,e}34380` (a job killed by the 48-h limit) moved there too.
- **The pilot now has 23 targets:** 20 completed, 3 failed; 11 grazing (G), 7 planet-like (P), 2 not converged (N);
  12 strictly converged; MCMC median 2.63 h, total 91 h.
  **The manuscript (Appendix A, abstract) and `manuscript/tables/` still use the 19-target numbers:**
  regenerate with `python scripts/collect_results.py` and update the text.
- Old notebook outputs (`notebooks/{logs,output,results}`) moved to `archive/old_runs/notebooks/`;
  `notebooks/data/` (FITS cache used by the walkthrough notebooks) kept.
- LaTeX build files removed from `manuscript/` (`main.pdf` kept).
