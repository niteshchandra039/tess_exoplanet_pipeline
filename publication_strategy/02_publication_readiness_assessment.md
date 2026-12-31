# 02 — Publication-readiness assessment (referee's view)

*31 December 2026. Assessed as an independent referee would assess the manuscript in
`manuscript/` together with the results that exist in the repository. Evidence: doc 01,
`SCIENTIFIC_CODE_AUDIT.md`, and the literature survey (doc 03).*

## 1. What a referee would actually receive today

* A method description of a v2 pipeline (manuscript §3) that has **never produced a posterior on
  real data**.
* Results sections that consist of TODO placeholders (§4, §7).
* An appendix (A) that is now an honest post-mortem of a v1 pilot whose numbers are unreliable.
* No validation on labelled control samples, no injection–recovery through the full pipeline, no
  isochrone stellar parameters.

## 2. Scores (0–10)

| Criterion | Score | Justification |
|---|---|---|
| Scientific originality | 5 | A homogeneous, quantitative re-analysis of the APC class has not been published (doc 03 §1). The only APC-specific work is a visual LATTE vetting preprint (Khan et al. 2026, arXiv:2607.08132). But each ingredient (transit+GP fits, odd/even, occultation, Gaia RUWE, density test) is standard. Originality must come from the *question*, not the toolkit. |
| Astrophysical significance | 3 | As framed (re-characterise APCs, assign rule-based labels), the expected output is a list of labels. No physical question is posed whose answer changes what we know. |
| Methodological rigour | 5 | Model choices are sound and the audit fixed the main defects, but thresholds are uncalibrated, blends cannot be localised (no pixel-level analysis), stellar priors are mixed-source, and the vetting tests have not been validated end-to-end. |
| Statistical reliability | 2 | No usable posterior exists. Rule-based class counts have unknown completeness and reliability. |
| Data quality | 6 | SPOC 2-min PDCSAP, all sectors, Gaia DR3: appropriate. No FFI targets, no follow-up data. |
| Reproducibility | 5 | Tests, audit scripts, provenance fields exist; dependencies unpinned, no CI, copies diverged, no hashes in outputs. |
| Novelty relative to literature | 4 | The sample is new as a modelled class, but recent work does homogeneous TOI re-vetting with calibration on TFOPWG labels (Tschudi 2026 preprint; Triple-9 catalogues; LEO-Vetter; ExoMiner++). Without calibration and a physical question, a referee will see "one more vetting catalogue". |
| Quality of interpretation | 3 | The draft risks reading uncalibrated labels as astrophysical fractions and a single high-b fit as a desert planet (doc 01 §5). |
| Potential impact | 4 | APCs are excluded from demographic samples (e.g. Sha et al. 2026) or assumed to be FPs (Beleznay & Kunimoto 2022) and enter mission target lists unvetted (Nascimbeni et al. 2025). A *calibrated* answer would matter to these users; a label list would not. |
| **Overall publication readiness** | **2** | |

## 3. Verdict

**Publishable after substantial additional research** — and, more specifically, *only after
re-framing the paper around a testable question*. In its current form (method + placeholders +
v1 post-mortem) it is **not publishable**. With the full v2 run but without calibration against
labelled TOIs it would likely be rejected or returned with major revisions on the grounds of
uncalibrated, unvalidated classifications.

## 4. Strongest objections a competent referee would raise

1. **"Your dispositions are uncalibrated."** What are the completeness and purity of PLANET-LIKE
   and EB-LIKE on TOIs whose true nature is known (CP/KP vs FP)? Without this, counts are
   meaningless. *(Fatal if unaddressed.)*
2. **"Blends are not tested."** TESS pixels are 21″; a recent analysis finds at least 42 per cent of
   145 examined TFOP false positives are blends with a source more than one pixel away (Pagés
   Navarrete 2026, preprint arXiv:2610.42009). Gaia neighbour depth tests without pixel-level
   centroids/difference images cannot exclude these. *(Major.)*
3. **"APC is a human label, not a physical class."** Any statement about "APCs" must be conditioned
   on observables, or it describes TFOPWG practice. *(Major; this is also the opportunity, doc 05.)*
4. **"What do we learn?"** A catalogue of labels without a population inference or a physical
   result is better suited to a data note. *(Major.)*
5. **"Stellar parameters are inconsistent."** Mixed TIC/FLAME/SIMBAD inputs without isochrone
   fits and without systematic error floors. *(Moderate.)*
6. **"Compare with existing vetters."** Results must be compared object-by-object with
   TRICERATOPS FPP, ExoMiner++ scores (where available), the Triple-9 dispositions and the LATTE APC
   preprint. *(Moderate.)*
7. **"Red noise."** Odd/even and occultation significances under correlated noise, validated by
   injections. *(Moderate.)*
8. **Reproducibility.** Pinned environment, released code and posteriors, provenance. *(Minor
   but required.)*
9. **Bibliography.** The manuscript's `gilbert2022` entry pairs the wrong title with AJ 164, 92
   (doc 03 §0). *(Minor, but a referee will notice.)*

## 5. What is already defensible

* The derived-parameter calculations (verified ≤ 0.7 per cent).
* The model design (un-flattened PDCSAP windows + GP, T14 parameterisation with density prior,
  wide k prior, dispersed starts) after the audit fixes — though Gilbert, MacDougall & Petigura
  (2022) on pseudo-density biases must be addressed explicitly.
* The v1 post-mortem as a cautionary methods appendix (failure modes of automated fits that look
  plausible).
* The descriptive finding (doc 05 §0) that APCs are strongly over-represented among
  giant-sized signals at P < 1 d (11 per cent of APCs versus about 1 per cent of CP/KP) and around
  hot stars — a fact that motivates, but does not by itself constitute, a result.
