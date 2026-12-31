# 11 — Research roadmap and decision milestones

*31 December 2026.*

**Effort basis:** one student plus a supervisor, part time. All estimates are in weeks of student
effort and are uncertain by a factor of about 1.5. Compute time runs in parallel where possible.

## Phase 1 — Literature survey and scientific audit (**done**)
* **Deliverables:** `SCIENTIFIC_CODE_AUDIT.md`, audit scripts and tests, and this
  `publication_strategy/` folder.
* **Remaining:**
  * Add ADS bibcodes to `references.bib`.
  * Read in full, rather than abstract only, the five papers the plan leans on most:
    * Beleznay & Kunimoto 2022;
    * Tschudi 2026;
    * Gilbert, MacDougall & Petigura 2022;
    * Castro-Ginard et al. 2024;
    * Kunimoto et al. 2025.
* **Effort:** 1 week.

## Phase 2 — Methodological corrections and baseline reproduction
* **Tasks:**
  * The prerequisites P0.1–P0.6 in doc 07.
  * The open audit items: SCI-004, -007, -008, -010, -012, -013, -016.
  * Eccentric fitting option.
  * Graded Gaia diagnostics.
  * DV centroid metrics.
* **Baseline:** a full science-mode v2 run on 3 known hot Jupiters (CP) and 3 known EBs (Prša) with
  literature parameters.
* **Depends on:** your approval of the code changes.
* **Effort:** 4–5 weeks.
* **Deliverables:** tagged release v2.1; benchmark report.
* **Success criteria:**
  * Benchmark planets reproduce literature R_p/R★, b and ρ★ within 2σ.
  * The EBs are flagged by at least one diagnostic.
  * All fits converge.
* **Decision D1 (go/no-go):**
  * If a benchmark planet is not recovered, or an EB passes every diagnostic, stop and fix the
    pipeline before any sample run.
  * If isochrone grids cannot be installed, decide on homogeneous FLAME/TIC parameters with
    systematic floors.

## Phase 3 — Data acquisition and timing pilot
* **Tasks:**
  * Count 2-min availability across all classes.
  * Build the matched samples (`build_samples.py`).
  * Run a timing pilot of 10 targets spanning P and sector count.
* **Depends on:** Phase 2. Your approval for MAST and Gaia queries and downloads, and for cluster
  use.
* **Effort:** 1–2 weeks, plus about 2 days of cluster time.
* **Deliverables:** sample files; timing and convergence table.
* **Decision D2 (compute):**
  * If the median cost exceeds 8 h on 4 cores per target, or the total exceeds the available
    allocation:
    1. Cut the cost first: skip the blind search for the calibration samples, cap the fit windows,
       use quick mode for the calibration fits, and run the robustness subset only.
    2. If that is still infeasible, reduce the labelled samples to the size the power analysis
       allows.
  * **Abandon the full-sample design** only if even about 150 + 150 labelled fits are infeasible.

## Phase 4 — Core analysis
* **Step 4a:** calibration runs on the matched CP/KP and FP samples.
* **Step 4b:** diagnostics table; classifier on the labelled data; mixture-recovery test (power
  analysis).
* **Step 4c:** freeze the model and git tag; run all analysable APCs.
* **Step 4d:** population inference of f_pl; per-object probabilities.
* **Effort:** 6–8 weeks, plus cluster time.
* **Decision D3 (calibration):**
  * If the cross-validated calibration fails (reliability outside the 95 per cent bands in more
    than 2 of 10 bins), or the mixture-recovery test under-covers, do not fit the APC mixture.
  * Revise the features or model first. If it is still failing, report H_A3 (information limit) as
    the primary result and re-target the paper (doc 10, RASTI or AJ).
* **Decision D4 (overlap):** if fewer than about 70 per cent of APCs lie within the common support
  of the labelled samples, restrict the population claim to that support and state it.

## Phase 5 — Independent validation and robustness
* **Tasks:**
  * Light-curve injection–recovery through the full pipeline.
  * Direction-D prior-predictive Pr(grazing).
  * An alternative parameterisation on a subset.
  * The systematic variations (Fig. 10).
  * External comparisons: TRICERATOPS runs, ExoMiner++, Triple-9, Prša, the LATTE preprint.
* **Effort:** 3–4 weeks.
* **Success criteria:**
  * The headline f_pl shifts by less than its statistical uncertainty under every variation.
  * Otherwise, report the result as systematics-limited.
* **Decision D5 (novelty check):** repeat the literature search for APC-focused work. If a
  calibrated APC study has appeared, re-position the paper as a comparison and an independent
  method. Do not suppress the overlap.

## Phase 6 — Scientific interpretation
* **Tasks:**
  * The f_pl by regime; the USP-giant case study.
  * Consequences for the APC = FP assumption and for target lists.
  * Follow-up priorities.
* **Effort:** 2 weeks.

## Phase 7 — Manuscript preparation
* **Tasks:**
  * Rewrite the manuscript to the blueprint (doc 12). Keep the v1 post-mortem as an appendix.
  * Prepare the machine-readable catalogue and the Zenodo release.
* **Effort:** 4 weeks.

## Phase 8 — Internal review and submission
* **Tasks:**
  * Internal review by at least one colleague outside the project.
  * Answer the doc 09 objections point by point in a checklist.
  * Post to arXiv at submission.
* **Effort:** 2 weeks.

## Summary timeline
About 23–28 weeks of student effort, which is roughly 6–8 months part time.

## When to abandon or redirect
* **Benchmark failure that cannot be fixed (D1):** stop. The pipeline is not fit for population
  inference.
* **Compute infeasible even at reduced scale (D2):** switch to direction B alone, the 54 USP giants
  plus about 50 + 50 labelled targets. That is a short paper.
* **Diagnostics uninformative (D3):** publish the information-limit result plus the calibrated
  framework (RASTI or AJ). Drop the population claim.
* **Scooped (D5):** re-position the paper as an independent comparison.
* **Do not pursue** a catalogue of uncalibrated labels under any outcome (doc 02 §4).
