# Prerequisites P0.1–P0.6 — status (31 Dec 2026)

| Step | Status |
|---|---|
| P0.1 commit + cluster sync | **Waiting for your go-ahead.** The cluster `src/` differs from local in 10 files; `provenance.py` is missing there. |
| P0.2 `pip install -e .` | Done locally (`--no-deps`). PBS script now fails fast if the package is not importable. **Cluster env not installed yet.** |
| P0.3 pin env | `environment.lock.yml` (local env that passed the suite); bounds fixed: pymc ≥ 6 < 7, arviz ≥ 1 < 2, exoplanet ≥ 0.6, celerite2 ≥ 0.3. No CI. |
| P0.4 provenance | `utils/provenance.py` → `metadata["provenance"]` (git commit, dirty flag, versions, TOI-table SHA-256); priors and sampler settings → `metadata["fit"]`. |
| P0.5 progress log | `SamplerProgress` callback: per-chain draw counts, divergences, elapsed time every 10 per cent. |
| P0.6 2-min availability | Done (below). |

Tests: 93 passed, 1 skipped; audit suite 9 passed, 1 xfailed.

## P0.6 result

Data sources: MAST metadata only (no light curves downloaded), TOI table 2026-06-28.
Script `p06_count_2min_availability.py`; outputs `p06_summary.csv` (one row per disposition) and `p06_tic_availability.csv` (one row per host).

| Disposition | TOIs | with SPOC 2-min | fraction | ≥ 2 sectors | FFI only (TESS-SPOC) | no SPOC product | median 2-min sectors |
|---|---|---|---|---|---|---|---|
| APC | 481 | 437 | 0.909 | 376 | 15 | 29 | 4 |
| CP  | 732 | 725 | 0.990 | 688 | 3 | 4 | 6 |
| KP  | 591 | 590 | 0.998 | 537 | 0 | 1 | 5 |
| FP  | 1244 | 982 | 0.789 | 713 | 161 | 101 | 2 |

What this means for the plan:

* **APC sample:** 437 analysable with 2-min data, not the ~340 estimated from the LATTE preprint's 72 per cent.
* **Calibration sample:** ample — 1315 CP/KP and 982 FP with 2-min data.
* **Coverage bias:** FPs have less 2-min coverage (79 per cent, median 2 sectors) than CP/KP (99 per cent, 5–6 sectors). The planet-vs-FP classifier must not be able to learn "few sectors → FP", so the calibration sets must be matched on sector count and S/N, as `06_proposed_research_plan.md` specifies.
* **FFI fallback:** not worth it for APCs (15 targets); the study can be 2-min only.

`_superseded_2026-12-31_ffi_query_bug/` holds the first run. Its FFI column was all zero because TESS-SPOC products sit under MAST collection `HLSP`, not `TESS`. Its 2-min counts are identical to the rerun.

## Cluster sync (31 Dec 2026)

P0.1 done by you: commit `2ea0f1c` pushed and pulled on pegasus; `pip install -e . --no-deps`
replaced an older `tess-pipeline 0.1.0` install. Cluster env versions match the local ones exactly
(17 packages). Cluster suite on hpc061: **93 passed, 1 skipped**.

## Next: timing pilot (drafted, not submitted)

`p07_select_timing_pilot.py` → `apc_list/timing_pilot_APC_list.csv`; run with
`qsub -J 0-9 pbs_query/run_timing_pilot.pbs` (output in `output_v2_timing_pilot/`).

| TOI | TIC | P (d) | T14 (h) | depth (ppm) | 2-min sectors |
|---|---|---|---|---|---|
| 1851.01 | 378976682 | 6.018 | 1.28 | 13910 | 1 |
| 5766.01 | 353225230 | 0.572 | 1.13 | 6530 | 1 |
| 5132.01 | 114516994 | 1.599 | 1.19 | 2590 | 2 |
| 4398.01 | 214243287 | 5.753 | 3.72 | 8852 | 4 |
| 2305.01 | 232079930 | 0.919 | 1.78 | 6719 | 3 |
| 4267.01 | 80783538 | 1.213 | 1.34 | 5110 | 5 |
| 224.01 | 70797900 | 705.6 | 1.92 | 101205 | 6 |
| 326.01 | 144336525 | 0.247 | 0.91 | 2174 | 9 |
| 153.01 | 231081369 | 7.632 | 2.05 | 4580 | 23 |
| 800.01 | 179308757 | 0.966 | 3.43 | 997 | 41 |

One random single-TOI host (seed 2026) per sector-count × period cell; TOI-800.01
(41 sectors, P < 1 d) is the expected worst case. Cost: 10 jobs × 4 cores, up to 24 h each
(≤ 960 core-hours ceiling; actual run times are what the pilot measures). Downloads the SPOC 2-min light
curves of these 10 hosts (~90 sectors in total) from MAST on the compute nodes.
