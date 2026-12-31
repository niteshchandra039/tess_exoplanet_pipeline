# 06 — Proposed research plan (direction A, with B as case study and D as validation)

*31 December 2026. Status labels: **[exists]** in the repository and verified; **[to build]**;
**[to decide]** needs a choice before data are looked at.*

## 1. Scientific framework

**Working title.**
*What are the TESS Ambiguous Planetary Candidates? A calibrated measurement of the planet fraction
of the APC class from TESS photometry and Gaia DR3.*

**Motivation.**
* 481 TOIs (6 per cent of the catalogue) carry the TFOPWG label APC.
* The community treats them in four inconsistent ways: as false positives, as excluded, as
  unlabelled, or as kept candidates (doc 03 §1).
* They concentrate where occurrence rates are most sensitive to contamination (doc 05 §0).
* The label's meaning has never been measured.

**Central question.**
What fraction of APCs are planets transiting the catalogued star? How does that fraction depend on
the signal and host properties? How much can TESS photometry plus Gaia DR3 decide, as a function of
S/N?

### 1.1 Objectives

**Primary objectives:**
1. Measure f_FP (equivalently f_pl = 1 − f_FP) of the APC class, with a credible interval.
2. Give every APC a calibrated posterior probability P(planet | data). Calibrated here means that,
   on held-out labelled TOIs, a stated probability matches the observed frequency.
3. Measure the information content of each diagnostic, and of their combination, as a function of
   S/N and crowding.

**Secondary objectives:**
4. Case study: the 54 giant-sized APCs at P < 1 d (direction B).
5. Validation study: how much of the posterior Pr(grazing) is prior-driven, and its dependence on
   S/N (direction D).
6. Consequence: rerun one published assumption with the measured f_FP — APC = FP in the hot-Jupiter
   false-positive rates of Beleznay & Kunimoto (2022) — and report the change. This is restricted to
   what can be recomputed from public numbers; if it cannot be reproduced faithfully, it is
   reported qualitatively.

### 1.2 Hypotheses and decision criteria

Decision criteria are fixed **before** the APC results are inspected.

**H_A1: f_FP > 0.5.**
* Supported if P(f_FP > 0.5 | data) > 0.95.
* Rejected if P(f_FP < 0.5 | data) > 0.95.
* Otherwise inconclusive; report the interval.

**H_A2: f_FP is higher for P < 1 d giants, and for hosts with T_eff > 7000 K or R★ > 2 R☉.**
* Supported if the posterior difference in f_FP between bins excludes 0 at 95 per cent.

**H_A3: the combined diagnostics achieve AUC ≥ 0.9 only above a S/N threshold.**
* Measured by cross-validated AUC and calibration in S/N bins on the labelled sample.
* The threshold is estimated, not assumed.
* A null result (AUC < 0.8 at all S/N) is reportable. It means that APC status reflects the limits
  of the data.

**H_B: at most 10 per cent of the 54 USP-giant APCs have P(planet) > 0.5.**

**H_D: for transit S/N below some value, the posterior Pr(grazing) is within 0.1 of its
prior-predictive value.**

### 1.3 Expected original contribution
* The first measurement of the planet content of a TFOPWG disposition class.
* A calibrated per-object catalogue.
* A quantified limit on what photometry plus Gaia can decide.
* A sharp answer for USP giants.

### 1.4 Physical interpretation framework
False-positive scenarios are mapped to diagnostics:

| Scenario | Diagnostics that respond |
|---|---|
| EB on target | odd/even difference at P or 2P; occultation above the planetary maximum; ellipsoidal variation; Pr(grazing) high with implied R_p above the radius ceiling; light-curve density inconsistent |
| Hierarchical triple (EB bound to target) | Gaia NSS / RUWE excess; density mismatch; diluted depth (Lockley et al. 2026: may show flat RVs) |
| Background or nearby EB blend | Gaia neighbour able to host the depth; DV difference-image centroid offset; chromatic depth (not available) |
| Planet on a binary host | RUWE excess but planet-consistent shape; radius biased by dilution |
| Planet | All diagnostics consistent with the host |

The density test is interpreted only after marginalising eccentricity (Dawson & Johnson 2012),
with the prior σ_e from Van Eylen & Albrecht (2015) for small planets and a broader one for giants
**[to decide]**.

## 2. Data and methodology

### 2.1 Samples
Freeze one TOI table version (the repository uses 2026-06-28) **[exists]**. Restrict every sample
to TOIs with SPOC 2-min light curves.
* **APC:** all 480 hosts (481 TOIs).
* **Planet class (labelled):** CP + KP.
* **FP class (labelled):** FP. FA is analysed separately, because false alarms are noise or
  systematics rather than astrophysical false positives.
* **Covariate-matched labelled subsets [to build]:**
  * Each labelled sample is matched to the APC distribution in log P, log depth, T_mag, T_eff, R★,
    expected S/N and TIC contamination ratio.
  * Matching method: nearest-neighbour or importance weights.
  * Size: about 300 CP/KP and 300 FP, set by compute; the power analysis is in §2.6.
* **External EB control:** Prša et al. (2022) EBs that are also TOIs, as an independent FP check.

### 2.2 Data acquisition and quality control
* **Already in place [exists]:**
  * lightkurve SPOC PDCSAP for all sectors, with quality bitmask default.
  * Gaia DR3 cone queries.
  * TIC v8.2.
* **To build:**
  * Gaia DR3 NSS and the IPD columns.
  * SPOC DV report metrics (difference-image centroid offsets and their significance) from MAST.
* **Quality control per target:**
  * The number of transits in the fit windows.
  * Convergence: R̂ ≤ 1.01, ESS_bulk ≥ 400 and ESS_tail ≥ 400, plus a divergence-fraction cap.
  * The catalogue/TLS duration-mismatch flag.
  * A fit-window coverage check.
* **Exclusions are logged, never silent.** A target that fails QC enters the analysis as "no
  diagnostic", not as dropped. Missing-data handling is part of the mixture model (§2.4).

### 2.3 Models
* **Transit + GP model [exists, audited]:**
  * Un-flattened PDCSAP windows.
  * celerite2 SHO GP, with per-sector offset and jitter.
  * Single planet: ln T14 is sampled and ρ★ derived. Multi-planet: ρ★ is shared.
  * k ≤ 1; dispersed chain starts.
* **Required change: fix SCI-004 [to build].** The split-normal density prior is mis-normalised.
* **Required change: optional eccentric fits [to build].** Needed for the density test.
* **Robustness check: an alternative parameterisation [to build].** Re-fit a 50-target subset with
  (r1, r2) b–k sampling (Espinoza 2018), or a simple umbrella split at b = 1 − k (Gilbert 2022).
  This tests the Pr(grazing) and pseudo-density biases (Gilbert, MacDougall & Petigura 2022).
* **Stellar parameters [to decide / to build]:**
  * Preferably, install the MESA grid and run isoclassify for all targets.
  * Otherwise, use Gaia FLAME and TIC homogeneously, with a systematic floor (for example 4 per
    cent on R★ and 5 per cent on M★; values **[to decide]**, justified from the literature) and one
    source per target.

### 2.4 Statistical framework
1. **Diagnostics x_i per target:**
   * the odd/even significance (with red-noise correction, SCI-007);
   * the occultation depth over the planetary maximum, as a significance;
   * Pr(grazing) and its prior-predictive value;
   * z_ρ, likelihood-only and eccentricity-marginalised;
   * RUWE over the sky-dependent single-star threshold (Castro-Ginard et al. 2024);
   * `ipd_frac_multi_peak`;
   * an NSS flag;
   * the minimum eclipse depth needed on the brightest viable Gaia neighbour;
   * the DV centroid offset significance;
   * the implied R_p (full-transit-conditioned) over the radius ceiling;
   * S/N.
2. **Class-conditional model:**
   * p(x | planet, s) and p(x | FP, s) are learned from the matched labelled samples, conditional on
     the nuisance covariates s (S/N, crowding).
   * The model is a **Bayesian logistic regression** with a small number of physically motivated
     terms and monotonic constraints where physics requires them.
   * Gradient-boosted trees are a robustness check only.
   * Interpretability is required: each term must have a physical reading.
3. **Label noise:** a contamination parameter ε for each labelled class, with a weak prior.
4. **APC mixture:** the APC diagnostic distribution is the mixture f_pl p(x | planet, s) +
   (1 − f_pl) p(x | FP, s).
   * f_pl is inferred hierarchically, overall and per bin (H_A2).
   * The posterior propagates classifier-parameter uncertainty by sampling.
   * Equivalent framing: prior-shift correction of calibrated probabilities.
5. **Per-object probability:** P(planet | x_i) under the inferred f_pl.
6. **Blinding:** fix the model, features and decision criteria on the labelled samples before the
   APC mixture is fitted. Record the git hash.

### 2.5 Uncertainty propagation and systematics
* **Per-target diagnostics** enter as posterior summaries, with their own uncertainties (for
  example the full Pr(grazing) and z_ρ posteriors). A measurement-error term goes into the
  regression.
* **Systematic variations, each reported as a shift in f_pl:**
  * the stellar-parameter source;
  * the GP kernel (SHO versus SHO + rotation term on a subset; Barros et al. 2020);
  * the matching scheme;
  * the label definition (CP only versus CP + KP);
  * the TOI table version;
  * eccentricity priors.

### 2.6 Validation
* **Calibration:** cross-validated reliability diagrams and AUC on the labelled samples, by S/N
  bin.
* **Recovery of f:** inject known mixtures by resampling labelled targets into fake "APC-like"
  samples with f_pl = 0.1–0.9. The method must recover f_pl within its stated uncertainty. This
  also fixes the required labelled-sample size (power analysis).
* **Full-pipeline injection–recovery:**
  * synthetic planets, EBs at 2P, and diluted EBs injected into real light curves of quiet TOI
    hosts;
  * measures the completeness and reliability of each diagnostic, especially odd/even under red
    noise.
* **External comparison, object by object:**
  * TRICERATOPS FPP/NFPP;
  * ExoMiner++ scores where published;
  * Triple-9 labels;
  * the LATTE APC preprint's surviving candidates;
  * the Prša EB catalogue.
* **Benchmarks [partly exists]:**
  * derived-parameter arithmetic (done);
  * a well-studied hot Jupiter recovered with literature parameters (for example TOI-121.01 /
    TIC 207081058 against its TOI values; a CP with published parameters should be added).

### 2.7 Reproducibility
* Pinned environment (conda lock).
* CI running the test suite.
* The git hash, dependency versions, TOI table version and priors written into every output.
* Seeds fixed.
* Code and posteriors released on Zenodo with a DOI.
* Machine-readable catalogue for CDS/VizieR.

## 3. Interpretation rules

These are set in advance, to avoid over-interpretation:
* **"Planet-like" means** P(planet | TESS + Gaia) > threshold. It does not mean "validated".
* **Validation** requires FPP < 0.015 with an imaging-dependent analysis (Giacalone et al. 2021).
  This project will not claim it without imaging.
* **Desert placement** of any candidate is reported with the full-transit-conditioned radius and
  its Pr(grazing). It is not a population claim.
* **Statements about "APCs"** are conditioned on the table version and on the 2-min-cadence
  selection.
