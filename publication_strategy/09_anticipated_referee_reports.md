# 09 — Anticipated referee reports for the proposed paper

*31 December 2026. Simulated reports on the paper as planned in doc 06 (not on the current draft,
which is assessed in doc 02). Each objection is paired with how the plan addresses it **during** the
research.*

## Referee 1: exoplanet astrophysicist

**Major comments:**

**M1.1 — "APC is a sociological label, not an astrophysical class. Is f_pl a property of the sky or
of the TFOPWG?"**
* *During research:*
  * Frame f_pl explicitly as the planet content of the class *as assigned in table version X*.
  * Show f_pl as a function of physical observables (Fig. 4b).
  * Compare APCs created in different years (assignment practice may have changed).
  * State plainly that the result informs users of the label: occurrence studies and target lists.

**M1.2 — "Planets on binary hosts are neither 'planet on catalogued host' nor 'false positive'."**
* *During research:*
  * Define the planet class as a planet orbiting the catalogued star, with any dilution allowed.
  * Report the RUWE/NSS-flagged hosts separately.
  * Give the dilution-corrected radius for planet-like cases.

**M1.3 — "A density mismatch is often eccentricity."**
* *During research:*
  * Marginalise eccentricity (Dawson & Johnson 2012) before z_ρ enters the model.
  * Run a sensitivity test with different eccentricity priors (Fig. 10).

**M1.4 — "Hierarchical triples can mimic everything you test (Lockley et al. 2026)."**
* *During research:* state that light-curve shape plus astrometry cannot exclude them. Quantify the
  upper bound on their contribution from the FP-labelled sample. List the multicolour follow-up that
  would be needed for the top candidates.

**M1.5 — "Desert claims."**
* *During research:* no population claim about the desert. Candidates are reported with their
  full-transit-conditioned radii and Pr(grazing). The desert question (direction C) goes to a
  follow-on paper.

**Minor comments:**
* Cite the correct Gilbert papers (doc 03 §0).
* Discuss the KP labels: known planets may be biased to well-characterised hot Jupiters.

## Referee 2: statistics and computation

**Major comments:**

**M2.1 — "Covariate shift: your labelled samples are not drawn like the APCs."**
* *During research:*
  * Match or reweight on P, depth, T_mag, T_eff, R★, S/N and crowding.
  * Check the overlap (common support) and drop APCs outside it, reporting them.
  * Show f_pl under two matching schemes.

**M2.2 — "Label noise and label leakage."**
* *During research:*
  * Include an ε term for label noise.
  * Use no ExoFOP comment text and no follow-up results as features, only data-derived
    diagnostics. A preprint documents leakage through ExoFOP comments.

**M2.3 — "Is the mixture identifiable? Prove you can recover f."**
* *During research:* the resampling recovery test (Fig. 7) is run before the APC fit, and its
  coverage is reported.

**M2.4 — "Your MCMC on grazing posteriors may be unreliable."**
* *During research:*
  * Dispersed starts (done locally).
  * Rank-normalised R̂ and ESS_tail, and the divergence fraction.
  * A subset re-fitted with an alternative parameterisation (r1, r2) or an umbrella split
    (Gilbert 2022).
  * Report Pr(grazing) agreement.

**M2.5 — "Prior-driven Pr(grazing)."**
* *During research:* direction D (Fig. 9). Pr(grazing) is used only where it is data-driven.

**M2.6 — "Reproducibility."**
* *During research:* pinned environment, CI, tagged code, Zenodo release of the code and of the
  posteriors, and provenance in every output.

**Minor comments:**
* Use a proper scoring rule (log-loss or Brier score), not only AUC.
* Report the classifier coefficients with intervals.
* Avoid hard thresholds in the scientific results.

## Referee 3: observations and interpretation

**Major comments:**

**M3.1 — "No pixel-level analysis; blends are the main TESS false positive."**
* *During research:*
  * Include the SPOC DV difference-image centroid offsets as a diagnostic.
  * Quantify on the FP sample how often blends evade all the diagnostics.
  * Cite the ≥ 42 per cent blend fraction among TFOP FPs (Pagés Navarrete 2026a, preprint) and
    compare it with our own blend-like fraction.

**M3.2 — "2-min cadence selection."**
* *During research:*
  * Count and report the selection.
  * Compare the observables of APCs with and without 2-min data, so a reader can judge any
    resulting bias.
  * Extension to FFI light curves is listed as future work.

**M3.3 — "Stellar parameters."**
* *During research:*
  * Isochrone fits if the grid is installed. Otherwise one homogeneous source with systematic
    floors.
  * Report f_pl under both, if both are available.

**M3.4 — "Comparison with existing vetting."**
* *During research:* object-by-object comparison with TRICERATOPS, ExoMiner++, Triple-9, the Prša
  EBs and the LATTE preprint (Fig. 11). Discrepancies are listed individually.

**M3.5 — "Interpretation of individual planet-like candidates."**
* *During research:*
  * Use no "validated" language.
  * Give follow-up recommendations with expected RV semi-amplitudes from mass–radius relations,
    marked as estimates.

**Minor comments:**
* Make clear which TESS sectors were used per target.
* Give the TOI table retrieval date.
* Describe how the APC = FP occurrence-rate re-assessment was reproduced, or drop it.

## Likely editorial risks
* **"A catalogue without new astrophysics."** Mitigated by the f_pl measurement and the
  consequences for occurrence rates and target lists. Lead with the question, not the catalogue.
* **"Mostly methods."** If the f_pl result is inconclusive, re-target the paper to RASTI or AJ as a
  calibrated-vetting methods paper, with the APC catalogue as the application.
