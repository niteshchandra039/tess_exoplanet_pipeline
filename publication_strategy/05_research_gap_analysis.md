# 05 — Research-gap analysis

*31 December 2026. Evidence: the literature review (doc 03, matrix in doc 04) and descriptive
statistics computed here from the repository's TOI table (`data/TOI_2026.06.28_09.42.00.csv`,
7931 TOIs). Each statistic below can be regenerated with a few lines of pandas; the commands are in
doc 07 §6.*

## 0. Facts from the data that frame every option [Established, descriptive]

| | APC | CP | KP | PC | FP | FA |
|---|---|---|---|---|---|---|
| N | 481 | 732 | 591 | 4780 | 1244 | 100 |
| median P (d) | 3.38 | 5.62 | 3.58 | 4.44 | 2.85 | 6.16 |
| median R_p (TOI, R⊕) | 12.9 | 3.3 | 13.0 | 10.8 | 9.9 | 3.5 |
| fraction with P < 1 d | 0.204 | 0.059 | 0.019 | 0.033 | 0.130 | 0.120 |
| **fraction with P < 1 d and R_p > 8 R⊕** | **0.112 (54)** | 0.007 (5) | 0.010 (6) | 0.014 (69) | 0.040 (50) | 0.010 (1) |
| fraction with T_eff > 7000 K | 0.114 | 0.019 | 0.022 | 0.081 | 0.190 | 0.070 |
| fraction with R★ > 2 R☉ | 0.173 | 0.046 | 0.056 | 0.112 | 0.239 | 0.120 |

* APCs are **not** a random subset of TOIs. In the observables that are known to correlate with
  false positives (giant size at ultra-short period, hot or large hosts), they look more like FPs
  than like CP/KP.
* The table holds **two large labelled classes** observed by the same mission and the same
  pipelines: 1323 CP+KP and 1244 FP. They can serve as ground truth for calibration. This is what
  makes a *measurement*, rather than an assertion, possible.
* APC creation dates run from 2018 to 2025 (35, 113, 69, 138, 58, 28, 19, 21 per year), so the
  class is not a single-sector artefact.

---

## Research direction A (RECOMMENDED): measure what the APC class is

### A1. The unresolved problem
The APC label is used as if its meaning were known, but its planet fraction has never been
measured.
* An occurrence-rate study assumes that APCs are false positives (Beleznay & Kunimoto 2022).
* Demographic studies exclude them (Sha et al. 2026).
* ML classifiers drop them as unlabelled (ExoMiner++, 2025).
* Mission target lists keep them (PLATO LOPS2: Nascimbeni et al. 2025).

These treatments cannot all be right. Whether APCs are mostly planets or mostly false positives
changes occurrence rates in the regimes where APCs cluster (short-period giants; hot hosts).

### A2. Evidence that the gap exists
* No published, quantitative, calibrated study of the APC class (doc 03 §1).
* The only APC-specific work is a qualitative visual-vetting preprint (Khan et al. 2026).
* There is no official APC definition. The only citable one is an assumption: "highly likely but
  not confirmed false positive" (Beleznay & Kunimoto 2022, §2.2.1).

### A3. Why it matters
* The class makes up 6 per cent of all TOIs.
* It is concentrated in regimes where occurrence rates are small and therefore sensitive to
  contamination: hot Jupiters around hotter stars, and the Neptunian desert (doc 03 §5).
* The question has a direct, quantitative consequence for published occurrence-rate assumptions.
* It also yields a follow-up-ready ranking for PLATO and ground-based programmes.

### A4. Research question
*What fraction of TESS APCs are transiting planets on the catalogued host, and which observable
diagnostics carry that information, once diagnostic performance is calibrated on TOIs whose nature
is known?*

### A5. Testable hypotheses
* **H_A1 ("APC ≈ FP").** The false-positive fraction of APCs, f_FP, is > 0.5. This is the
  assumption of Beleznay & Kunimoto (2022).
  * **Reject H_A1 if** the 95 per cent credible interval of f_FP lies below 0.5.
  * **Alternative:** f_FP is consistent with the resolved TOI-wide false-positive rate, which is
    about 20–30 per cent (MacDougall et al. 2023).
* **H_A2 (regime dependence).** f_FP is higher for giant-sized signals at P < 1 d and for hosts
  with T_eff > 7000 K or R★ > 2 R☉ than in the rest of the APC class.
  * **Test:** compare the posteriors of f_FP across bins.
* **H_A3 (information content).** With TESS photometry plus Gaia DR3 alone, the diagnostics
  separate planets from FPs well only above a transit S/N threshold. Below it, the ambiguity is
  intrinsic.
  * **Measure:** the area under the curve (AUC) and the calibration of the diagnostics as a
    function of S/N.
  * **Prior expectation:** a decisive threshold near S/N ≈ 50, from Díaz et al. 2014.
  * **A null result is informative:** it would mean that APC status reflects real limits of the
    data, not neglect.

### A6. Data and computing
* **Data (all public):**
  * TOI table and ExoFOP dispositions.
  * SPOC 2-min PDCSAP light curves and SPOC DV reports, including centroid-offset statistics.
  * Gaia DR3: astrometry, RUWE, IPD parameters, the non-single-star (NSS) catalogue and
    neighbours.
  * TIC v8.2.
  * The Prša et al. (2022) TESS EB catalogue.
  * Optional: TRICERATOPS FPPs computed locally, and published ExoMiner++ scores.
* **Computing:**
  * About 1100 targets in total: 480 APCs, plus about 300 CP/KP and about 300 FP matched to the
    APC distribution.
  * The cost per target is unknown until one full v2 run completes. Observed so far for
    TOI-1179.01 (7 sectors): ≈ 20 min search, ≈ 8 min MAP and starts, then sampling.
  * Planning figure: 2–6 h on 4 cores, so 10–25 k core-hours. That needs the IUCAA cluster.

### A7. Method (summary; full plan in doc 06)
1. Run the *identical* corrected v2 pipeline on the APC, CP/KP and FP samples. Freeze the code
   version before looking at APC results.
2. Compute per-target diagnostics:
   * odd/even;
   * occultation relative to the planetary maximum;
   * Pr(grazing), together with its *prior-predictive* value;
   * the light-curve-only stellar density, marginalised over eccentricity;
   * graded Gaia binarity: RUWE relative to the sky-dependent single-star threshold,
     `ipd_frac_multi_peak`, an NSS match;
   * the required blend depth for each Gaia neighbour;
   * the SPOC DV difference-image centroid offset;
   * the implied radius against a radius ceiling.
3. Learn p(x | planet) and p(x | FP) from the labelled samples. Correct for covariate shift by
   matching or reweighting in (P, depth, T_mag, T_eff, R★, S/N, crowding).
4. Infer f_FP of the APC class as a mixture weight, with hierarchical uncertainty, and the
   per-object posterior P(planet | x).
5. Validate:
   * cross-validated calibration (reliability) diagrams;
   * held-out FP/CP;
   * injection–recovery through the full pipeline;
   * comparison with TRICERATOPS, ExoMiner++, Triple-9 and the LATTE preprint.

### A8. Expected contribution
* The first measured planet fraction of a TFOPWG disposition class, with its regime dependence.
* A per-object, calibrated probability catalogue for 480 APCs.
* A quantified statement of how much TESS photometry plus Gaia can say about such signals as a
  function of S/N.
* A short list of high-probability planets (follow-up targets) and of high-probability EBs.

### A9. Limitations and risks
* **Labelled classes may differ from APCs** in ways the matching misses ("ambiguity selection").
  * Mitigation: condition on S/N and crowding; run a sensitivity analysis with different matching
    schemes.
  * Residual risk: medium.
* **Label noise.** Some FPs are planets and a few CPs are FPs. Mitigation: a label-noise term in
  the mixture model.
* **Blends cannot be fully excluded without pixel-level analysis or imaging** (Collier et al.
  2026; Pagés Navarrete 2026a).
  * Mitigation: use the SPOC DV centroid offsets.
  * Report the claims as *"on-target planet versus FP, given TESS + Gaia"*, not as validation.
* **Compute cost.** Go/no-go after the timing pilot (doc 11).
* **The label is not physical.** f_FP describes the class as TFOPWG assigned it at the table
  date. Record the table version; repeat on a later table if available.

### A10. Has it already been done?
No. The closest works are:
* uniform re-vetting without calibration on astrophysical FPs (Triple-9; LEO-Vetter);
* calibration on TFOPWG labels for a different sample (M-dwarf hosts: Tschudi 2026, preprint);
* qualitative APC vetting (Khan et al. 2026, preprint).

None measures the APC class's planet fraction. Residual risk: another group could publish while
this work is in progress. Mitigation: post a preprint as early as possible.

---

## Research direction B: are there ultra-short-period giant planets among the APCs?

* **Problem.**
  * 54 APCs (11 per cent) are giant-sized (TOI R_p > 8 R⊕) at P < 1 d.
  * Only 11 CP/KP TOIs occupy this regime.
  * Genuine giants at P < 1 d are rare and valuable (tidal-decay laboratories). EBs at twice the
    period, or blends, mimic them easily.
* **Evidence of the gap.** The table above. No study addresses this sub-population of APCs. The
  CNN-based USP search (Pagés Navarrete 2026a) targets small USP planets and real-FP blends, not
  APC giants.
* **Question.** How many of the 54 are consistent with a planet on the catalogued host, rather than
  an EB at 2P or a blend?
* **Hypothesis H_B.** Almost all are false positives.
  * Expected signatures: an odd/even difference at 2P, an occultation, or a light-curve density
    inconsistent with the host.
  * At most a few remain viable.
* **Data and method.** A subset of direction A, with extra diagnostics:
  * a fit at 2P;
  * a radius ceiling as a function of irradiation (Thorngren & Fortney 2018);
  * ellipsoidal and beaming signals.
* **Contribution.** A clean answer for a striking sub-population and a short list of possible USP
  giants for RV.
* **Risks.**
  * The sample is small.
  * The result may be "all EBs". That is useful but narrow.
  * As a stand-alone paper it is a short letter or a research note. It works best as the headline
    case study of direction A.

---

## Research direction C: false-positive contamination of the Neptunian desert and ridge

* **Problem.** Published TESS analyses disagree on whether a distinct Neptunian ridge exists:
  Castro-González 2026 find one; Cui et al. 2026b find it is not required. Desert occupancy is
  about 0.08 per cent (Cui et al. 2026a). A handful of false positives, or of grazing planets whose
  radii are biased by the full-transit assumption, could change these conclusions. Desert TOIs are
  prone to hierarchical-triple false positives with flat RVs (Lockley et al. 2026, preprint).
* **Question.** How sensitive are the desert and ridge occupancy measurements to false-positive
  contamination and radius bias among the PC/APC candidates in that region?
* **Hypothesis.** The ridge excess at 5–8 R⊕ is robust or not robust to removing candidates with
  calibrated P(FP) > 0.5.
* **Data.** About 96 APCs plus several hundred PCs in the region, run through the calibrated
  framework of A.
* **Contribution.** Bears directly on an active debate.
* **Risks.**
  * It needs an occurrence-rate framework (completeness), which the project does not have.
  * The decisive evidence is RV or multicolour follow-up, which the project cannot provide.
  * Overlaps with groups that have dedicated follow-up.
  * Best as a **follow-on paper** once A's calibrated probabilities exist.

---

## Research direction D (methods): prior-driven grazing probabilities in automated catalogues

* **Problem.** The b–k prior volume grows with k when grazing solutions are allowed (Espinoza
  2018). At moderate S/N, posteriors leak into grazing space (Gilbert 2022). Pseudo-density
  parameterisations carry implicit biases (Gilbert, MacDougall & Petigura 2022). The v1 pilot
  showed all three effects. No one has quantified, across a survey sample, how much of the reported
  Pr(grazing) is prior-driven.
* **Question.** For TESS-quality data, how does the posterior Pr(grazing) compare with its
  prior-predictive value as a function of S/N, and when does the grazing diagnostic carry
  information?
* **Contribution.** A methods note (RASTI or AJ). It is also a necessary internal validation for A,
  because Pr(grazing) is one of A's diagnostics.
* **Risks.** Overlaps with Gilbert 2022. Moderate significance on its own.

---

## Directions considered and rejected

* **"Search APC light curves for additional planets."** Increases the number of fitted signals
  without a question. Blind multi-planet searches of TOI hosts already exist (e.g. Munavar Hussain
  & Kunimoto 2025).
* **"Train a deep classifier on TOI dispositions."** ExoMiner++ exists. Label leakage through ExoFOP
  text has been reported. Machine learning would add opacity without a physical question. A simple,
  interpretable, calibrated model is preferable (doc 06).
* **"Publish the homogeneous catalogue of APC parameters."** Without calibration, this is the
  "uncalibrated labels" paper a referee would reject (doc 02 §4).

---

## Ranking

| Direction | Novelty | Significance | Feasibility | Risk | Publication potential |
|---|---|---|---|---|---|
| **A — measured planet fraction of the APC class** | High | Medium–high | Medium (compute; matching) | Medium | **High** (MNRAS/AJ main paper) |
| B — USP giants among APCs | Medium–high | Medium | High | Low–medium | Medium (stand-alone); high as part of A |
| C — desert/ridge contamination | Medium | High | Low–medium | High | Medium–high, later |
| D — prior-driven grazing probabilities | Medium | Low–medium | High | Low | Medium (RASTI/AJ note) |

**Recommendation: direction A, with B as its main case study and D as a required validation
component; C is a follow-on.**
* Direction A is the only option that turns the project's distinctive asset, a homogeneous Bayesian
  + Gaia analysis, into a *measurement* that answers a question other researchers rely on.
* It reuses almost all of the existing code.
* It has an informative outcome whichever way the hypotheses fall.
* This recommendation comes from the evidence above (gap verified, labelled data available,
  informative null result), not from preference. It should be revisited if the timing pilot or the
  calibration pilot fails (doc 11, decision points).
