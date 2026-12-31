# 08 — Figures and tables plan

*31 December 2026. **Nothing below exists yet** except Fig. 1's inputs (the TOI table). Each figure
states what would be concluded under the favoured outcome **and** under the alternatives, so that
the analysis is not designed to produce a particular answer.*

## Primary science figures

### Fig. 1 — Where the APCs sit
* **Question:** how do APCs differ from the labelled classes in observable space?
* **Data:** TOI table: APC, CP+KP, FP, PC.
* **Axes:** log P against log R_p (TOI values). Side panels: marginal histograms of P, depth,
  T_eff and R★. The Mazeh et al. (2016) desert lines and the Castro-González et al. (2024) ridge
  band are overlaid.
* **Statistics:** fraction per class in each region, with binomial intervals.
* **Expected reading:** APCs over-populate the short-period giant and hot-host regions.
* **Alternative:** if the over-representation disappears after restricting to 2-min targets, the
  effect is a selection artefact. Report that.
* **Comparison:** Beleznay & Kunimoto (2022) APC treatment.

### Fig. 2 — Diagnostic distributions by class
* **Question:** which diagnostics separate planets from false positives?
* **Data:** diagnostics for the matched CP/KP and FP samples, with APCs overlaid.
* **Layout:** small multiples, one per diagnostic:
  * odd/even σ;
  * occultation significance;
  * Pr(grazing);
  * z_ρ;
  * RUWE over its sky threshold;
  * ipd_frac_multi_peak;
  * blend depth;
  * DV centroid offset σ;
  * R_p over the radius ceiling.
* **Representation:** empirical CDFs with bootstrap bands.
* **Expected:** occultation, odd/even and Gaia terms separate; Pr(grazing) separates only at high
  S/N.
* **Alternative:** if no diagnostic separates, H_A3 is supported, and the APC ambiguity is
  intrinsic to the data.

### Fig. 3 — Calibration and information content
* **Question:** are the probabilities calibrated, and how does discrimination depend on S/N?
* **Panel (a):** reliability diagram, cross-validated, 10 bins, with Wilson intervals.
* **Panel (b):** AUC against transit S/N bin, with bootstrap intervals. The Díaz et al. (2014) S/N
  ≈ 50 mark is shown for reference.
* **Expected:** calibrated within the intervals; AUC rises with S/N.
* **Alternative:** miscalibration means the mixture result cannot be trusted. Stop and revise the
  model (decision point D3).

### Fig. 4 — The measured planet fraction of the APC class (headline)
* **Question:** what is f_pl?
* **Panel (a):** posterior of f_pl, overall. Reference lines:
  * f_pl = 0.5, the H_A1 boundary;
  * the TOI-wide resolved false-positive rate of about 20–30 per cent (MacDougall et al. 2023);
  * the assumption APC = FP (f_pl = 0).
* **Panel (b):** f_pl per bin: P < 1 d giants versus the rest; T_eff; R★; S/N.
* **Expected:** f_pl < 0.5, with a strong bin dependence.
* **Alternatives:**
  * f_pl ≈ 0: the APC = FP assumption is justified, and the community practice is confirmed.
  * f_pl broad: the data cannot decide; report the information limit.

### Fig. 5 — Per-object probabilities
* **Question:** which APCs are likely planets, and which are likely EBs or blends?
* **Panels:** P(planet) against P (a) and against R_p (b), with marker size showing S/N. The
  candidates with P(planet) > 0.9 are labelled, and the LATTE-preprint survivors are marked.
* **Expected:** a small set of high-probability planets.
* **Alternative:** if there are none, report that, with the S/N limits.

### Fig. 6 — USP giant APCs (case study B)
* **Question:** can any of the 54 be planets?
* **Panel (a):** odd/even at 2P against occultation significance.
* **Panel (b):** implied full-transit R_p against the irradiation-dependent radius ceiling
  (Thorngren & Fortney 2018).
* **Panel (c):** phase-folded light curves of the survivors.
* **Expected:** nearly all are EB-like.
* **Alternative:** if several survive, they become RV targets of high value.

## Validation and robustness figures

### Fig. 7 — Mixture-recovery test
Injected against recovered f_pl, for resampled pseudo-APC samples. Requirement: coverage of the 68
and 95 per cent intervals. This figure also documents the power of the analysis.

### Fig. 8 — Full-pipeline injection–recovery
Detection probability of each diagnostic against injected S/N, for three cases: an EB at 2P, an
occultation of a given depth, and a diluted EB. The ground truth is known by construction.

### Fig. 9 — Prior-driven grazing probabilities (direction D)
* **Axes:** posterior Pr(grazing) against prior-predictive Pr(grazing), coloured by S/N.
* **Expected:** convergence to the 1:1 line at low S/N.
* **Consequence:** if the two coincide for most APCs, Pr(grazing) is excluded as a diagnostic below
  that S/N.

### Fig. 10 — Robustness
Shift in the median f_pl, with intervals, under each systematic variation:
* stellar source;
* GP kernel;
* matching scheme;
* label definition;
* eccentricity prior;
* table version;
* parameterisation, (r1, r2) against T14.

### Fig. 11 — Comparison with other vetters
* **Panel (a):** P(planet) against TRICERATOPS FPP.
* **Panel (b):** P(planet) against ExoMiner++ score, where available.
* **Panel (c):** confusion matrix against the Triple-9 labels.
* **Interpretation:** agreement supports the method. Disagreements are listed individually, and are
  not averaged away.

### Diagnostic appendix figures
* Convergence summary for every fit: R̂, ESS_bulk/tail, divergences.
* Benchmark hot Jupiters: posterior against literature values.
* The v1 post-mortem: the existing Appendix A figures, relabelled as failure modes.

## Tables

| Table | Content | Exists? |
|---|---|---|
| 1 | Samples: selection, sizes and exclusions for APC, CP+KP, FP and the EB control | No |
| 2 | Priors and model settings | Yes (manuscript Table, to be updated for k ≤ 1 and the start dispersion) |
| 3 | Diagnostics: definitions, physical scenario, and the sign and monotonic constraint in the model | No |
| 4 | Classifier coefficients with intervals | No |
| 5 | f_pl overall and per bin; robustness shifts | No |
| 6 (machine-readable, CDS) | Per-APC catalogue: TOI, TIC, fitted parameters with intervals, all diagnostics, P(planet), QC flags, git hash | No |
| 7 | USP-giant APCs: diagnostics and verdicts | No |
| A1 | Convergence and run-time statistics | No (v1 table exists for the post-mortem) |
