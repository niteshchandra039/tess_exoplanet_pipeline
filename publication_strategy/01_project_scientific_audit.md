# 01 — Scientific audit of the project

*Prepared 31 December 2026. Evidence sources: this repository (cluster copy at commit `7ef6b4f`,
clean), the local working copy (same commit **plus 17 uncommitted files** of later fixes, see §1.3),
`SCIENTIFIC_CODE_AUDIT.md` (9 December 2026, with its Section 12 fix log), the diagnostic scripts in
`audit/`, `runs/pilot_v1/`, the aborted v2 check in the local `runs/v2_check/`, and the TOI table
`data/TOI_2026.06.28_09.42.00.csv`. Nothing in the repository was modified to produce this document.*

Labels used throughout: **[Established]** verified by code reading plus an executed check;
**[Preliminary]** supported by one test or one target; **[Hypothesis]** plausible, untested;
**[Speculation]** stated for completeness only.

---

## 1. What the project is, reconstructed independently

### 1.1 Scientific objective (as implemented, not as advertised)

The project aims to re-analyse, homogeneously, every TESS Object of Interest whose TFOPWG
disposition is **APC (Ambiguous Planetary Candidate)**: 481 TOIs on 480 stars in the NASA Exoplanet
Archive TOI table of 28 June 2026. The stated goals (manuscript §1) are to (i) recover credible
planets, (ii) identify signals whose morphology or implied stellar density is incompatible with a
planet orbiting the catalogued host, and (iii) quantify how often the ambiguity is morphological
rather than observational. A two-paper plan exists (`docs/review/03_next_version_plan.md`):
Paper I = method + pilot + validation; Paper II = full catalogue.

### 1.2 Computational workflow (v2, verified by reading the code)

1. TOI table (local CSV) → all signals on the host; APC signals first; FP/FA signals masked, not
   fitted *(local fixes only)*.
2. TIC v8.2 (VizieR) → Gaia DR3 (target match on magnitude, neighbours within 3 TESS pixels, FLAME) →
   SIMBAD; per-parameter merge. **Isochrone fitting (isoclassify) is coded but has never run:**
   the MESA grid `mesa.h5` is absent on both machines.
3. SPOC 2-min PDCSAP light curves, all sectors (lightkurve).
4. Savitzky–Golay flattening, used only for TLS (and, before the fix, for the occultation test).
5. TLS refinement of catalogue ephemerides, then a blind TLS search for extra signals (SDE ≥ 9).
6. Windowed, un-flattened PDCSAP → `exoplanet` transit model + `celerite2` SHO GP, per-sector offset
   and jitter; single planet: ln T14 sampled and ρ★ derived, ρ★ prior as a potential; multi-planet:
   shared ln ρ★.
7. Staged MAP → NUTS (dense mass matrix) → derived parameters → convergence check
   (R̂ ≤ 1.01, ESS_bulk ≥ 400).
8. Vetting: odd/even, occultation, Pr(grazing), light-curve-only ρ★ (importance reweighting),
   Gaia RUWE/NSS host binarity, Gaia neighbour blend depths → rule-based provisional disposition
   (UNDETERMINED / EB-LIKE / V-SHAPED / BLEND-POSSIBLE / PLANET-LIKE) plus flags.

### 1.3 State of the code

| Copy | Commit | Contains |
|---|---|---|
| Cluster (`pegasus`) | `7ef6b4f` "audited", clean | Audit fixes SCI-001, -002 (ordering + tables), -005, -009 |
| Local working copy | `7ef6b4f` + 17 modified/new files, **uncommitted** | Also: k ≤ 1 prior and boundary flag (SCI-006), FP/FA masking, Appendix A post-mortem (SCI-003), catalogue-T14 fallback and duplicate-signal guard (found 9 Dec 2026) |

**Consequence:** a production run started from the cluster copy today would reproduce two defects
that were fixed locally, including the duplicate-signal defect that invalidated the first v2 check
(§2.2, NEW-1). The local changes must be committed and synchronised before any run.

### 1.4 What has actually been accomplished

| Item | Status |
|---|---|
| v2 pipeline code, 88 unit/regression tests passing locally (75 at the cluster commit) | Done |
| Independent code audit, 16 findings, P1 fixes with regression tests | Done (local) |
| v1 pilot (19 APCs in the manuscript; 23 run directories) | Done, **judged unreliable** |
| v2 on real data, any target | **Never completed.** The one attempt (TOI-1179.01, 121.01, 1060.01; quick mode) exposed a new defect; the rerun was cut off mid-sampling when the session ended. **No v2 posterior exists.** |
| Isochrone stellar parameters | Not available (grid absent) |
| Validation on control samples (CP/KP, known EBs) | Not started |
| Injection–recovery of the vetting tests through the full fit | Not started (unit-level synthetic tests only) |
| Full APC production run | Not started |
| Manuscript | Structure and method text exist; results sections are TODO placeholders; Appendix A is a v1 post-mortem |

---

## 2. Physical and mathematical correctness

### 2.1 Verified correct [Established]

* Derived-parameter arithmetic: a/R★, R_p, a, T_eq, insolation recomputed independently from the
  stored posteriors with astropy constants; agreement ≤ 0.7 per cent for all 20 completed pilot
  fits (`audit/scripts/01_pilot_recompute.py`, `04_benchmark.py`).
* Transit geometry (Winn 2010 T14), its inversion for ρ★, Earth–Sun benchmark, Stassun et al. (2019)
  Gaia→TESS magnitude relation, the grazing-probability definition, the importance-reweighting
  density test (`audit/tests`).
* `exoplanet` limb-darkened light curve versus `batman`: ≤ 0.01 ppm for k = 0.1–1 including
  b up to 0.99 (1 + k) (`audit/scripts/07_…`).
* Occultation-bound approximation (0.8 µm monochromatic) within 4 per cent of a band-integrated value.

### 2.2 Defects and their status

| ID | Issue | Severity | Evidence | Consequence | Status |
|---|---|---|---|---|---|
| SCI-001 | Occultation test on SG-flattened curve | High | 29–55 % of a 2000-ppm eclipse survives flattening | EBs classed as planets | Fixed: local baseline + box per event on un-flattened flux; 99–100 % recovery, \|SNR\| < 1 under variability |
| SCI-002 | APC not always "planet 0"; tables keyed on index | High | 3 hosts mis-attributed; TOI-2227.02 never tabulated | Wrong parameters printed under an APC | Fixed (ordering, per-TOI matching); FP/FA masking local only |
| SCI-003 | v1 numbers rest on invented stellar inputs, a frozen chain, divergent fits | High (manuscript) | 4 invented hosts in the 19; TOI-1094 sd = 0; 5 divergent fits | Manuscript claims unsupported | Addressed in text (local); tables still v1 by design |
| SCI-004 | Split-normal ρ★ prior normalised per side | Medium (latent) | log-density jumps by −1.10 at the mode | Biases ρ★ towards the smaller-error side when errors are asymmetric | **Open** (xfail test) |
| SCI-005 | Identical chain starts | Medium | PyMC source | R̂ blind to second modes | Fixed locally (curvature-scaled dispersion); **does not explore a distant grazing mode** |
| SCI-006 | k ≤ 0.5 prior bound | Medium | 15–16 % of samples at k > 0.45 for 3 pilot fits; one APC needs k ≈ 0.9 | Radii of EB-like fits are prior-set lower limits | Fixed locally (k ≤ 1, boundary flag) |
| SCI-007 | Odd/even significance assumes white noise | Medium (suspected) | Not tested under red noise | Over-confident EB flags | **Open** |
| SCI-008 | Mixed-source stellar parameters; TIC [M/H] unused | Medium | Code reading | Inconsistent ρ★ priors | **Open** |
| SCI-010 | USP/long-period refinement; 4 APCs lack a period | Low–Medium | TLS raises on inverted window | Silent fallback to catalogue ephemeris | **Open** |
| SCI-012 | Convergence check fails open if column names change | Low | Code reading | Unconverged fits labelled converged | **Open** |
| SCI-013 | Unpinned environment; no CI; no provenance in outputs | Medium | `requirements.txt` asks for ArviZ ≥ 0.16 though ≥ 1 is needed | Irreproducible | **Open** |
| SCI-014 | Gaia epoch propagation | Low | Median offset small; 1 APC 9.5″ | Rare mis-match | Requires network check |
| SCI-016 | Silent default T14 = 3 h | Low | Code reading | Mis-sized windows | **Open** |
| NEW-1 | TLS T14 grossly wrong at short P (0.17 h vs catalogue 1.04 h for TOI-1179.01) → transit left unmasked → **same signal accepted again as a second planet** | High | v2 check log, 9 Dec 2026 | Degenerate 2-planet fit; would affect many short-period APCs (98 have P < 1 d) | Fixed locally (catalogue T14 when ratio > 2; alias/duplicate guard), 7 regression tests |
| NEW-2 | Package not installed; driver needs `PYTHONPATH=src` | Low | First v2 attempt failed on import | Batch jobs fail at start | Open (`pip install -e .`) |
| NEW-3 | Run time | Medium (feasibility) | TOI-1179.01: TLS refinement + blind search ≈ 17–22 min; MAP + start dispersion ≈ 8 min; 55 600 cadences in fit windows (48 % of the data at P = 1.26 d) | ~480 targets need a cluster; batch mode gives no progress output | Open (needs timing data from a completed run) |
| NEW-4 | Manuscript bibliography: `gilbert2022` pairs a wrong title with AJ 164, 92 | Low | Crossref | Mis-citation | Open (doc 03 §0) |

### 2.3 Hard-coded thresholds that drive classifications

All disposition thresholds are **uncalibrated**: odd/even 3σ, occultation 3σ above a planetary
maximum (geometric albedo 0.5, no redistribution), Pr(grazing) > 0.5, R_p > 25 R⊕, |z_ρ| > 3,
RUWE > 1.4, k-bound fraction > 5 per cent, SDE ≥ 9, catalogue/TLS T14 ratio 2. None has been tested
against labelled TOIs. The rule order (first match wins) is itself a modelling choice that
determines the class counts the paper would report.

---

## 3. Statistical and data issues

### 3.1 Uncertainty propagation
R★ is propagated as a split normal into R_p; T_eff into T_eq. Stellar-parameter *systematics*
(TIC v8 vs Gaia FLAME vs isochrones) are not propagated. Without the isochrone grid, ρ★ priors
come from catalogue M★ and R★ of mixed origin (SCI-008).

### 3.2 Robustness of what exists
* **v1 pilot:** unreliable (SCI-003). Only 7 of the 23 run directories are "usable" by the new
  criteria (converged, no divergences, measured stellar inputs). The headline "8/16 grazing" is
  shaped by the k ≤ 0.5 bound, identical chain starts and a flattened likelihood. [Established]
* **v2:** never run to completion on real data. The single attempt revealed NEW-1. [Established]

### 3.3 Selection effects of the sample
The APC class is defined by **human TFOPWG decisions**, not by a physical criterion. It is therefore
a selection on (i) what follow-up was attempted and (ii) how ambiguous its outcome was. Any
population statement about "APCs" is a statement about this decision process unless it is
conditioned on observables. Compared with the other dispositions in the same table:

| Disposition | N | median P (d) | median R_p (R⊕) | median depth (ppm) | fraction P < 1 d |
|---|---|---|---|---|---|
| APC | 481 | 3.38 | 12.9 | 5280 | 0.20 |
| FP | 1244 | 2.85 | 9.9 | 2870 | 0.13 |
| PC | 4780 | 4.44 | 10.8 | 5273 | 0.03 |
| KP | 591 | 3.58 | 13.0 | 10 095 | 0.02 |
| CP | 732 | 5.62 | 3.3 | 1984 | 0.06 |
| FA | 100 | 6.16 | 3.5 | 1184 | 0.12 |

[Established, descriptive] APCs are dominated by giant-planet-sized, short-period signals; 98
(20 per cent) have P < 1 d, a regime in which Jupiter-sized planets are intrinsically rare,
whereas EBs (at twice the period) are common. This is the most important input to the
research-direction choice (doc 05).

### 3.4 Observational limitations
2-min SPOC targets only (FFI-only APCs are not covered); TESS pixels are 21″, so blends are the
main astrophysical false-positive channel and photometry alone cannot localise the source (no
centroid/difference-image analysis is implemented); no radial velocities; no high-resolution
imaging; dilution by known Gaia neighbours is not modelled in the fit.

---

## 4. Agreement with established findings

* The v1 radius of TOI-1179.01 (5.1 R⊕) disagrees with the TOI value (8.7 R⊕); the v1 fit was
  high-b with ρ★ 2.4σ below the prior. The TOI-table T_eq for TOI-1060.01 is inconsistent with its
  own period and stellar parameters (the pipeline value is the consistent one). Neither discrepancy
  can be resolved until v2 runs. [Preliminary]
* The excess of grazing posteriors seen in v1 is qualitatively what eclipsing-binary contamination
  predicts, but is not a measurement (§3.2). [Hypothesis]

## 5. Overinterpretation risks in the current draft

1. Class counts from an uncalibrated rule chain presented as astrophysical fractions.
2. "Planet-like" read as "planet": the label means only that no implemented test failed; blends,
   which TESS photometry cannot exclude, remain.
3. Population statements about "APCs" that are really statements about TFOPWG triage.
4. Desert-planet claims from a single high-b fit.

## 6. Reproducibility

Strengths: seeded sampling, per-field provenance of stellar parameters, a test suite, audit
scripts. Weaknesses: unpinned dependencies; no CI; package not installed; no git hash or
dependency versions written into outputs (SCI-013); cluster and local copies diverged; the
isochrone grid, dust maps and download caches are machine-specific.

## 7. Overall verdict on the current scientific state

* **Code:** largely sound after the P1 fixes; derived-parameter physics verified. **Not validated
  end-to-end** on real data or on labelled control samples.
* **Results:** none usable. The v1 pilot is a documented failure analysis; v2 has produced no
  posterior.
* **Most consequential open risks:** uncalibrated disposition rules; no blend localisation; mixed
  stellar priors without isochrones; run-time feasibility for 480 targets.
