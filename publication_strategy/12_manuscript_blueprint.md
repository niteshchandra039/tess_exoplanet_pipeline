# 12 — Manuscript blueprint

*31 December 2026.*

**Legend:**
* **[EXISTS]** — text, code or result already in the repository, verified.
* **[ADAPT]** — exists but must be revised.
* **[TO GENERATE]** — does not exist; depends on analysis not yet run.

No result below is presented as known.

## Title (provisional)
*What are the TESS Ambiguous Planetary Candidates? A calibrated measurement of the planet fraction
of the APC class from TESS photometry and Gaia DR3*

## Abstract framework

All quantities are **[TO GENERATE]**. This is a structure, not an abstract.
1. **Context.**
   * 481 TOIs are labelled APC.
   * They are treated inconsistently: assumed false positives in occurrence studies, excluded from
     demographic samples, kept in mission target lists.
2. **Aim.** Measure their planet fraction and its dependence on observables.
3. **Method.**
   * Homogeneous transit + GP fits of SPOC photometry.
   * Gaia DR3 astrometric and photometric companion diagnostics.
   * A classifier calibrated on CP/KP and FP TOIs.
   * A mixture model for the class.
4. **Results:** f_pl with its interval [TO GENERATE]; its regime dependence; the number of
   high-probability planets; the outcome for the USP giants; the information limit with S/N.
5. **Implications:** for the APC = FP assumption and for target selection.

## 1. Introduction **[ADAPT]**
* **Keep** the existing motivation paragraphs on the APC class and on Gaia
  (`manuscript/sections/01_introduction.tex`).
* **Add:**
  * The inconsistent use of the APC label, with citations: Beleznay & Kunimoto 2022; Sha et al.
    2026; Valizadegan et al. 2025; Nascimbeni et al. 2025.
  * The single qualitative APC study (Khan et al. 2026, preprint).
  * Calibrated vetting precedents: Thompson et al. 2018; Kunimoto et al. 2025; Tschudi 2026.
  * The S/N limit of photometric validation (Díaz et al. 2014).
* **End with** the research question and hypotheses H_A1–H_A3.

## 2. Literature context and gap **[TO GENERATE from doc 03]**
A short section or part of the introduction. It must cite the closest works explicitly and state
how this paper differs (doc 04, matrix).

## 3. Data and samples **[ADAPT]**
* **Existing:** `02_sample.tex` describes the APC sample and the TOI table.
* **Add:**
  * The 2-min selection and its counts.
  * The matched CP/KP and FP samples and the matching variables.
  * The EB control sample.
  * Gaia DR3 products (RUWE, IPD, NSS); SPOC DV metrics.
  * The exclusions table (Table 1).

## 4. Methods

### 4.1 Stellar parameters **[ADAPT]**
Use one homogeneous source with systematic floors, or isochrones. Fix SCI-004 and SCI-008 first.

### 4.2 Transit + GP model **[EXISTS/ADAPT]**
* `03_method.tex` already describes the audited model, including k ≤ 1, dispersed starts and the
  local-baseline occultation test.
* **Add:** the eccentric option, and the convergence criteria with ESS_tail and the divergence
  fraction.

### 4.3 Diagnostics **[ADAPT]**
* Existing tests: occultation, odd/even, Pr(grazing), density test.
* **Change:** odd/even with red-noise inflation and at 2P; graded Gaia binarity; blend depths;
  centroid offsets; the radius ceiling.
* **Remove the rule-based disposition from the science chain.** Keep it only as a descriptive label,
  or drop it.

### 4.4 Calibration and population model **[TO GENERATE]**
* Bayesian logistic regression with label noise.
* Covariate-shift handling.
* The APC mixture for f_pl.
* Per-object probabilities.
* Blinding and freezing procedure.

## 5. Validation **[TO GENERATE]**
* Benchmarks (hot Jupiters, EBs).
* Mixture-recovery test (Fig. 7).
* Full-pipeline injection–recovery (Fig. 8).
* Prior-driven Pr(grazing) (Fig. 9).
* Robustness (Fig. 10).
* External comparison (Fig. 11).
* The existing audit checks of the derived-parameter arithmetic **[EXISTS]** go here briefly.

## 6. Results **[TO GENERATE]**
* 6.1 Where the APCs sit (Fig. 1). The descriptive statistics already exist **[EXISTS: doc 05 §0]**
  and must be recomputed on the 2-min sample.
* 6.2 Information content of the diagnostics (Figs 2–3).
* 6.3 The planet fraction of the APC class (Fig. 4; Table 5).
* 6.4 Per-object probabilities and follow-up priorities (Fig. 5; Table 6).
* 6.5 Ultra-short-period giant APCs (Fig. 6; Table 7).

## 7. Discussion **[TO GENERATE]**
* What the APC label encodes, and consequences for occurrence rates (the APC = FP assumption) and
  target lists.
* Limits of TESS photometry plus Gaia: blends, hierarchical triples, the S/N limit.
* Relation to the Neptunian desert and ridge debate. Candidates only, no population claim; a
  pointer to future work.

## 8. Limitations **[TO GENERATE]**
* The 2-min selection.
* The label as a non-physical class.
* Label noise.
* No imaging or RVs.
* Stellar-parameter systematics.
* Compute-driven sample sizes.

## 9. Conclusions **[TO GENERATE]**
One numbered answer per hypothesis.

## Appendix A: v1 pilot post-mortem **[EXISTS]**
`A1_pilot_v1.tex`, rewritten on 9 December 2026. Shorten it, and keep it as a cautionary methods
appendix on failure modes that look plausible.

## Appendix B: catalogue description **[TO GENERATE]**
Column definitions for the machine-readable Table 6.

## Data and code availability **[ADAPT]**
`09_data_availability.tex` exists. Add the Zenodo DOI for code and posteriors, the CDS catalogue,
the TOI-table version and the git tag.

## References **[ADAPT]**
* Merge `publication_strategy/references.bib` into `manuscript/references.bib`.
* **Fix** `gilbert2022` (doc 03 §0).
* Add ADS bibcodes.
* Remove every `note = {VERIFY …}` after checking each entry.

## What must not appear in the paper
* The v1 numbers as results.
* Class counts from the rule chain presented as astrophysical fractions.
* "Validated" without an FPP analysis that includes imaging.
* Desert population claims.
* The present placeholder abstract sentence about TOI-1179.01 (already converted to a TODO).
