# Scientific code audit: TESS APC re-analysis pipeline

*Audit date: 9 December 2026. Repository: `main` @ `5c1989f` (clean). Environment: conda `exo_model`
(PyMC 6.0.1, ArviZ 1.2.0), `PYTHONNOUSERSITE=1`.*
*Scope: the v2 pipeline in `src/tess_pipeline/`, the batch driver `run_apc.py`, the paper scripts
`scripts/`, the v1 pilot outputs in `runs/pilot_v1/` and the manuscript claims built on them.*
*No production code, data or outputs were changed during the audit. All diagnostics are in `audit/` (see `audit/README.md`).*
*Update 9 Dec 2026 (after approval): P1 fixes SCI-001, -002, -005, -006 and -009 applied; see
Section 12 "Fix log". FP/FA signals are now masked, not fitted, and Appendix A is kept as a v1
post-mortem (your decisions). All P1 items are done.*

**What was executed (all offline; no downloads, no MCMC runs):**

| Item | Result |
|---|---|
| Production test suite `pytest -q` | 62 passed, 1 skipped (slow injection test, `RUN_SLOW` not set) |
| `audit/scripts/01_pilot_recompute.py` | recomputes a/R★, R_p, T_eq, a, Pr(grazing) for all 20 completed pilot fits |
| `audit/scripts/02_v2_bug_checks.py` | reproduces defects A–H (output in `audit/results/02_v2_bug_checks.txt`) |
| `audit/scripts/03_tls_out_of_range.py` | TOI refinement for an ultra-short-period signal |
| `audit/scripts/04_benchmark.py` | benchmark table (Section 8) |
| `audit/tests/test_audit_sanity.py` | 7 passed; 4 expected failures (`xfail(strict=True)`), each on its assertion, each a confirmed defect |

**What was not executed:** the v2 pipeline has never been run end-to-end on real data (by me or, per
`SESSION_LOG.md`, before). No v2 posterior exists. The synthetic v2 injection recovery quoted in
`SESSION_LOG.md` §7 was **not** re-run here. No network queries were made (Gaia, TIC, SIMBAD, MAST).
Findings that need those are marked *Requires verification*.

---

## 1. Executive summary

* **The v1 pilot numbers in the manuscript cannot be trusted as science results.**
  Status: *Unreliable*. In the 20 completed fits, 6 hosts use stellar parameters that v1 invented:
  a "Torres 2010" mass and/or a "Teff-scaling" radius. Two of these hosts are class-P candidates
  (TOI-1085.01, TOI-1114.01). TOI-1039.01's R_p = 205 R⊕ comes from an invented R★ = 8.6 R☉.
  TOI-1094.01's chains never moved from their initial values. Three fits with divergences
  (139, 13 and 13) are still given a class. The manuscript discloses the invented values
  (dagger in the table), but the abstract still makes a hot-Neptune-desert claim from these data.
* **The v2 pipeline is "Not yet validated".** Its core physics checks out:
  * transit geometry, Kepler's law, R_p, a, T_eq, insolation, the Gaia→TESS magnitude relation
    and the p_grazing definition all match my independent calculations;
  * the derived-parameter arithmetic reproduces to ≤ 0.1 per cent.
* **Two confirmed v2 defects would systematically bias the paper's main product, the dispositions:**
  * **SCI-001.** The secondary-eclipse test runs on a light curve whose phase-0.5 eclipse has
    already been 45–71 per cent removed by the Savitzky–Golay flattening. EBs therefore pass as
    planets. This affects every target.
  * **SCI-002.** On hosts with more than one TOI, "planet 0" is not always the APC. The paper tables
    then attribute another TOI's posterior and vetting result to the APC's TOI number. Three hosts
    are wrong outright, and a fourth fits a known false positive jointly with a shared ρ★.
* **Medium-severity issues that undermine the grazing / EB science:**
  * all NUTS chains start at the same point (SCI-005), which weakens R̂ exactly where the
    question is bimodal (grazing versus full transit);
  * a hard k ≤ 0.5 prior bound truncates EB-like posteriors (SCI-006);
  * the split-normal density prior has the wrong normalisation (SCI-004, latent until isochrone
    grids are installed).
* **Reproducibility is weak (SCI-013):** dependencies are unpinned and inconsistent with the code,
  there is no CI, and the outputs carry no git commit or dependency versions.

**Bottom line:**
* **v1 numbers:** not defensible.
* **v2 code:** physically sound in its core, but the vetting and tabulation layers need the fixes in
  Section 9 before a pilot rerun.
* **v2 science outputs:** none exist yet, so none can be validated.

---

## 2. Repository architecture (what the code actually does)

```
apc_list/APC_list.csv (481 TOIs, 480 TICs; NASA Exoplanet Archive TOI table 2026-06-28)
  │
  ├─ run_apc.py ── one TESSAnalysis per TIC (max_planets=2, mode test/quick/science)
  │
  ▼  analysis/session.py run order
 1 resolve_target        data/metadata.py      ra/dec from the local TOI CSV (no epoch handling)
 2 lookup_archive_period catalogs/nasa_archive.py
                         every TOI row on the TIC (any disposition, FP/FA included), sorted
                         CP<KP<PC<APC<FA<FP, then pl_pnum, then TOI; epochs BJD→BTJD
 3 query_tic             catalogs/stellar.py   TIC v8.2 via VizieR mirrors → MAST
 4 query_gaia            catalogs/gaia.py      DR3 cone 63″ + FLAME join; target = source within 5″
                         whose predicted T best matches TIC Tmag
 5 characterize_star     catalogs/stellar.py   per-parameter merge TIC → Gaia → SIMBAD;
                         isochrone (isoclassify) overrides if ~/.isoclassify/mesa.h5 exists
                         [it does not on this machine → always "catalog"/"partial"]
 6 load_lightcurves      data/download.py      SPOC 120-s PDCSAP, all sectors
 7 preprocess            data/preprocess.py    per sector: clip (20σ/5σ) → SG flatten (401 cad, poly 3,
                         known transits masked ±1.5 T14) → stitch.  Used ONLY for TLS and the secondary test.
 8 search_period         transit/detection.py, tls.py
                         TLS refinement of each catalogue P in a narrow window, then blind TLS
                         for extra signals (SDE ≥ 9); fallback = catalogue ephemeris
 9 fit_transit           data/windows.py + inference/transit_model.py
                         un-flattened PDCSAP, per-sector normalised, windows ±max(3 T14, 0.3 d);
                         transit (exoplanet, quadratic LD, Kipping q) + SHO GP + per-sector offset/jitter;
                         1 planet: sample ln T14 → ρ★ derived, ρ★ prior as Potential;
                         ≥2 planets: shared ln ρ★; staged MAP → NUTS (adapt_full, seed 42)
10 derive_planet_params  transit/parameters.py a/R★ from ρ★,P; R_p = k R★; T_eq(A=0, full redistr.); S
11 check_convergence     inference/diagnostics.py R̂ ≤ 1.01, ESS_bulk ≥ 400, 0 divergences
12 vet                   vetting/              odd/even on GP-detrended windows; secondary on the
                         SG-flattened curve; Pr(grazing); z_ρ via importance reweighting;
                         Gaia RUWE/NSS/multipeak; blend required depth; rule-based class
13 figures / save        visualization/, results.py, io/export.py; DONE.json written last
  │
  ▼
scripts/collect_results.py → manuscript/tables/*   (takes planets[0] and vetting.planets[0] per TIC)
scripts/make_paper_figures.py → manuscript/figures/*
```

Undocumented or easy-to-miss behaviour found while tracing:

* All TOIs on a host are fitted jointly, including FP and FA dispositions.
* The APC is not guaranteed to be signal 0 (SCI-002).
* The flattened light curve, not the fitted PDCSAP, feeds the secondary-eclipse test (SCI-001).
* A missing T14 silently becomes 3 h in masks, windows and vetting (SCI-016).
* v1 pilot outputs (`runs/pilot_v1`) were produced by `inference/bayesian.py` +
  `archive/scripts/run_multi.py`. Its model differs from v2 in several ways:
  * it fits flattened flux with a GP on top;
  * multi-planet fits average the per-planet ρ★;
  * T14 is capped at 0.5 d;
  * when ρ★ has no error, a 10 per cent width is assumed.

---

## 3. Critical scientific errors (confirmed)

### SCI-001 — Secondary-eclipse test is run on a light curve that has had the eclipse filtered out
**Severity:** High · **Status:** Confirmed → **Fixed** (Section 12) · **Scope:** systematic, every target

**File and line:**
* `vetting/__init__.py:100-104`: the test uses `results.lightcurve`, the flattened curve.
* `data/preprocess.py:114-122,172-179`: only the primary transits are masked from the SG trend.

**Affected function:** `run_vetting` → `lightcurve_tests.secondary_eclipse_test`; the `EB-LIKE`
rule in `disposition.classify`.

**Scientific consequence:** A Savitzky–Golay filter of 401 cadences (13.4 h, or 3 T14 if longer)
follows a few-hour dip at phase 0.5. The measured occultation depth is biased low, so the
"secondary > planetary maximum" criterion misses eclipsing binaries. Their disposition becomes
PLANET-LIKE / V-SHAPED / BLEND-POSSIBLE instead of EB-LIKE. This biases the paper's headline
fractions towards planets.

**Evidence:** `02_v2_bug_checks.txt` block B. In synthetic data, a 2000-ppm eclipse with T14 of
1.5 / 3 / 5 / 8 h is recovered at 1995 / 1984 / 1987 / 1972 ppm unflattened, but at 1107 / 588 /
758 / 694 ppm after the pipeline's own `preprocess()`. That is 29–55 per cent of the true depth.

**Reproduction:**
* `python audit/scripts/02_v2_bug_checks.py` (block B)
* `audit/tests/test_audit_sanity.py::test_secondary_eclipse_depth_preserved_by_flattening`
  fails: 639 ppm against 2000 ppm.

**Root cause:** the flatten mask covers transits only; the vetting stage reuses the TLS product.

**Recommended correction (choose one):**
* (a) Measure the occultation on the un-flattened PDCSAP data, in windows at phase 0.5:
  `build_fit_data(..., include_secondary=True)` exists for this. Use a local linear/GP baseline.
* (b) At minimum, also mask phase 0.5 ± 0.75 T14 when flattening.

Option (a) also allows free-phase scans for eccentric EBs.

**Validation test:** the xfail test above must pass with a 20 per cent tolerance. Add T14 = 1, 4,
8 h variants.

### SCI-002 — APC signal is not always planet 0; tables attribute another TOI's results to the APC
**Severity:** High · **Status:** Confirmed → **Fixed**, including the FP/FA policy (Section 12) · **Scope:** 5 of 480 hosts

**File and line:**
* `catalogs/nasa_archive.py:88-89,247-260`: ordering by disposition rank.
* `analysis/stages/period.py:93`
* `scripts/collect_results.py:80-82,105,116-118`: uses `a.iloc[0]` of the APC list together with
  `planets[0]` / `vetting.planets[0]`.

**Scientific consequence:** For TIC 119292328 (TOI-512.01 CP, 512.02 APC), TIC 354518617
(2540.01 PC, 2540.02 APC) and TIC 396720998 (709.02 PC, 709.01 APC), the fitted planet 0 is the
CP/PC. Its R_p, b, ρ★ and disposition would be printed under the APC's TOI number. This is the
"catalogue identifier assigned to the wrong planet" failure mode.

In addition:
* TIC 95122849 fits TOI-5478.02 (FP) jointly with the APC, sharing ρ★. A false positive therefore
  constrains the APC's stellar density.
* TIC 405425498 has two APCs (2227.01, 2227.02). Only one is ever tabulated, and
  `run_apc.py` de-duplicates TICs.

**Evidence:** `02_v2_bug_checks.txt` block E.
`test_apc_signal_is_planet_zero` fails with `'CP' == 'APC'` for TIC 119292328.

**Root cause:** row ordering serves the "best ephemeris first" logic, but downstream code assumes
index 0 = APC.

**Recommended correction:**
* Carry `toi` through `detections → planets → vetting`. `vetting` already stores `toi`.
* In `collect_results.py`, emit one row per APC TOI, matched on `toi` and never on index.
* Decision needed from you: whether FP/FA TOIs should be excluded from the joint fit, or fitted
  without a shared ρ★.

**Validation test:** a unit test over all 480 hosts asserting that every APC TOI maps to exactly
one fitted planet with the same `toi`.

### SCI-003 — Pilot (v1) results quoted in the manuscript rest on invented inputs, a frozen chain and divergent fits
**Severity:** High (for the manuscript) · **Status:** Confirmed → **Addressed** (Appendix A kept as a post-mortem; Section 12) · **Scope:** `runs/pilot_v1`,
Appendix A, abstract, `manuscript/tables/*`

**File and line:**
* `runs/pilot_v1/TIC */TIC*_metadata.json` (stellar `*_source` fields)
* `scripts/collect_results.py:165-174`: the class rule ignores divergences.

**Evidence** (`audit/results/01_pilot_recompute.csv`):

| Problem | Targets |
|---|---|
| M★ = "Torres et al. 2010" and/or R★ = "Derived (Teff scaling)" (v1 bug B9, removed in v2) | TOI-1149.01, 1251.01, 124.01, **1085.01 (class P)**, **1114.01 (class P)**, **1039.01 (class G; R★ = 8.60 R☉ → R_p = 205 R⊕)** |
| Chains frozen at their initial values: b = 0.1000, T14 = 3.000 h, k = 0.06091 with sd = 0 in all 4 chains, R̂ = 3.78 (v1 BJD/BTJD bug) | TOI-1094.01. Correctly class N, but its R_p = 15.2 still appears in `pilot_results.csv` |
| Class G assigned despite divergences | TOI-1124.01 (139), TOI-1012.01 (13), TOI-1123.01 (13) |
| Posterior mass piled against the k ≤ 0.5 bound (> 14 per cent of samples at k > 0.45) | TOI-1124.01, 1286.01, 1012.01, 1123.01 (see SCI-006) |

**Scientific consequence:**
* The claim "8/16 posteriors are grazing with R_p = 46–205 R⊕" mixes prior-truncated radii with one
  invented stellar radius.
* Two of the six "planet-like" candidates have invented stellar masses. For TOI-1085.01 this
  produces the z_ρ = −7.2 headline tension.
* The derived-parameter arithmetic itself is correct (Section 8), so the problem is the inputs.

**Recommended correction:**
* Do not quote v1 numbers as results.
* Keep Appendix A only as a description of v1 failure modes, or replace it with the v2 pilot.
* Exclude divergent fits from the classification. Drop class-N rows from the CSV or mark them
  explicitly.

**Validation test:** `collect_results` must refuse any `*_source` containing "Torres" or
"scaling", and must not classify fits with divergences above 0.1 per cent.

---

## 4. Programming and logical bugs

### SCI-004 — Split-normal ρ★ prior normalised per side (discontinuous at the mode)
**Severity:** Medium · **Status:** Confirmed · **Scope:** latent; active only for asymmetric errors
(isochrone path)

**File and line:**
* `inference/transit_model.py:154-158` and `166-170`
* mirrored in `vetting/shape.py:167-168`

**Evidence:** the potential is `−½((ρ−μ)/σ_side)² − ln σ_side`. With σ− = 0.1 and σ+ = 0.3, the
log density jumps by −1.10 at μ (density ratio 0.33). The prior gives Pr(ρ > μ) = 0.50 instead of
σ+/(σ−+σ+) = 0.75 (block A). `test_split_normal_prior_continuous_at_mode` fails.

**Consequence:** It biases ρ★, and through it b and R_p, towards the side with the smaller error.
z_ρ stays self-consistent because the reweighting divides out the same wrong form.

**Correction:** replace `−ln σ_side` by the constant `ln[√(2/π)/(σ−+σ+)]`, or drop it, in both
places.

**Test:** the xfail test.

### SCI-005 — All NUTS chains start from the identical MAP point
**Severity:** Medium · **Status:** Confirmed (by source) → **Fixed, local dispersion only** (Section 12) · **Scope:** systematic

**File and line:** `inference/transit_model.py:301-306` (`init="adapt_full"`, `initvals=MAP`).
In PyMC 6.0.1, `pymc/sampling/mcmc.py:1712,1970-1977`, jitter is applied only for the
`jitter+*` inits.

**Consequence:** R̂ is a between-chain diagnostic. Its power to reveal multimodality depends on
dispersed starts (Gelman & Rubin 1992; Vehtari et al. 2021). The APC question is often bimodal
(grazing versus full transit in b–k), so identical starts can report R̂ ≈ 1 for a single-mode
posterior and underestimate Pr(grazing). Seed 42 is fixed, which keeps runs reproducible.

**Correction:**
* Use `init="jitter+adapt_full"`, or start chains from MAPs found at b_frac ∈ {0.2, 0.6, 0.95}.
* Report a multimodality check on b (e.g. per-chain medians).

**Test:** a two-mode toy model in which chains started apart must give R̂ > 1.01.

### SCI-006 — Hard upper bound k ≤ 0.5 on the radius ratio
**Severity:** Medium · **Status:** Confirmed → **Fixed** (bound raised to k ≤ 1; Section 12)

**File and line:** `inference/transit_model.py:123` (v1: `priors.py:122-125`, same bound).

**Evidence:**
* Four pilot posteriors have 15–16 per cent of samples at k > 0.45 (`01_pilot_recompute.csv`).
* TOI-7388.01 has a TOI depth of 77 per cent, which needs k > 0.5. Five APCs are deeper than
  10 per cent (block G).

**Consequence:** For grazing and EB-like signals, R_p and Pr(grazing) are shaped by the prior
boundary. The quoted "implied radii" are lower limits set by the prior, not measurements.

**Correction:**
* Raise the bound to about 1, or parameterise grazing geometry explicitly (the plan's "grazing
  reparameterisation").
* Report when more than 5 per cent of the posterior mass lies within 10 per cent of a bound.

**Test:** an injected k = 0.6 grazing eclipse must not pile up at a prior edge.

### SCI-009 — PBS array range does not match the target list
**Severity:** Low · **Status:** Confirmed → **Fixed** (Section 12)

`pbs_query/run_apc_array.pbs` uses `-J 0-480`, but `run_apc.py:510` de-duplicates to 480 TICs, so
index 480 raises `IndexError`. TOI-2227.02 shares its TIC with 2227.01 (see SCI-002).
`test_pbs_array_range_matches_target_list` fails.

**Correction:** `-J 0-479`, and track per-TOI products.

### SCI-010 — Ultra-short / long / period-less APCs
**Severity:** Low (refinement) / Medium (no period) · **Status:** Confirmed / Suspected

`period.py:140-142` clamps the TLS refinement window to [0.5, 100] d. For the 22 APCs with
P < 0.5 d and the 4 with P > 100 d, the window is inverted. TLS then raises, and the code falls
back to the catalogue ephemeris with a warning (`03_tls_out_of_range.txt`). This is handled, but
these targets never get a refined ephemeris.

Four APCs have no catalogue period. `query_archive_all` skips them, so only the blind search
runs. Any SDE ≥ 9 signal, possibly unrelated, would then be fitted and tabulated as the APC.
*Suspected; not executed on those targets.*

**Correction:**
* Widen the config range per target.
* For period-less APCs, require the blind signal's epoch to match the TOI epoch, or mark the
  target "single transit / not fitted".

### SCI-012 — Convergence check would pass silently if ArviZ column names change
**Severity:** Low · **Status:** Confirmed (latent)

`inference/diagnostics.py:288-343`: if `r_hat` or `ess_bulk` is missing, the corresponding
criterion is skipped and the fit counts as converged. With ArviZ 1.2 the columns are present, and
I checked that a two-mode toy gives `converged=False` (R̂ = 1.83). `ess_tail` is not checked.

**Correction:** fail closed (`converged=None` → not usable), and add ESS_tail.

### SCI-016 — Silent default T14 = 3 h and solar defaults in the alternative backends
**Severity:** Low · **Status:** Confirmed

A missing T14 becomes 3 h in:
* `windows.py:66,77`
* `transit_model.py:61`
* `detection.py:103`
* `vetting/__init__.py:62`
* `lightcurve_tests.py:113`
* `inference.py:60`

No APC lacks a TOI duration, so the current impact is nil. `batman_model.py:119` and
`phoebe_model.py:129` default to R★ = M★ = 1. Those backends are not used for production.

**Correction:** raise or flag instead of substituting.

---

## 5. Hardcoded values and assumptions

Classes:
* **A:** physical constant
* **B:** justified assumption
* **C:** configurable scientific parameter
* **D:** dangerous

| Value | Where | Class | Comment |
|---|---|---|---|
| R☉ 6.957e10 cm, L☉ 3.828e33, T☉ 5772 K, ρ☉ 1.40984 g cm⁻³ | constants, stellar.py, isochrone.py | A | IAU 2015 B3 nominal (Prša et al. 2016) ✔ |
| G = 6.674e-8 | transit_model.py:49, parameters.py:159 | A | CODATA-2018 6.6743e-8 ✔ |
| 52.91572 in a/R★ = (C ρ P²)^⅓ | parameters.py:331, bayesian.py:206 | A (inexact) | Exact value is 52.864; a/R★ bias +3×10⁻⁴ (block H). Negligible; replace with `RHO_CONST`. |
| R☉/R⊕ = 109.20 | parameters.py:361, shape.py:154 | B | Uses mean R⊕ (6.371e8). The IAU equatorial value gives 109.08 (0.1 per cent). State the convention. |
| AU 1.496e13, R☉/AU = 1/215.032 | constants, parameters.py | A | ✔ |
| T_eq = T_eff √(R★/2a) | parameters.py:369 | B | Zero Bond albedo, full redistribution; stated in Methods ✔ |
| Planet occultation bound: (2/3)^¼ dayside, A_g ≤ 0.5, λ = 0.8 µm | lightcurve_tests.py:211-227 | B | Cowan & Agol 2011 dayside ✔. Monochromatic vs band-integrated differs by ≤ 4 per cent (block C) ✔ |
| **k ∈ [0.005, 0.5]** | transit_model.py:123 | **D** | SCI-006 |
| T14 ∈ [0.25, 4] × T14_TOI (and ≤ 0.45 P) | transit_model.py:145-146 | C | A wrong TOI duration (> 4×) is truncated. Report bound proximity. |
| v1: T14 ≤ 0.5 d, ρ★ width 10 per cent if missing | priors.py:136-139, bayesian.py:213 | D | Affects the pilot. 2 APCs have T14 > 12 h; TOI-1149.01 has 25 per cent of its posterior at the bound. |
| P prior σ = T14/(4 n_orb), t0 prior σ = T14/4 | transit_model.py:119-120 | C | Data-informed (TLS on the same data). Too tight if the catalogue fallback ephemeris has drifted more than T14/4. |
| ρ_GP ≥ 1.5 T14; window prior | transit_model.py:193-204 | B/C | Physically motivated; speed test pending |
| Ecc. Beta(0.867, 3.03), e < 0.95 | transit_model.py:136-141 | B | Kipping 2013b ✔ |
| q1, q2 ~ U(0,1) | transit_model.py:128-129 | B | Kipping 2013a ✔. No stellar LD prior; acceptable, but weakens b for grazing fits. |
| Supersampling only if texp > 200 s | transit_model.py:184 | B | 120-s data are not supersampled. Fine for T12 ≫ 2 min; a 200-s FFI is not supersampled (strict `>`). |
| RUWE > 1.4; ipd_frac_multi_peak > 2; NSS > 0 | gaia_checks.py:363-364 | B | Literature conventions; uncalibrated for this sample |
| Odd/even 3σ, secondary 3σ, Pr(grazing) 0.5, \|z_ρ\| 3, R_p 25 R⊕ | disposition.py:438-442 | C | Uncalibrated; the paper says so ✔ |
| SDE ≥ 9 | constants.py:33 | B | Hippke & Heller 2019 ✔ |
| Target match 5″; neighbours 63″; blend radius 42″; TESS pixel 21″ | gaia.py:32-34, gaia_checks.py:386 | C | Brighter neighbours beyond 2 px can still blend |
| SG window 401 cadences, poly 3, clip 20σ/5σ, mask ±1.5 T14 | constants.py, preprocess.py | C | SCI-001 |
| Isochrone default errors when missing: Teff 150 K, log g 0.2, [Fe/H] 0.2, JHK 0.03, Gaia floor 0.01, ϖ 0.05 mas | isochrone.py:126-137 | C | Reasonable, but hidden. No Gaia parallax zero-point correction (Lindegren et al. 2021). |
| `max_planets=2` | run_apc.py:470 | C | — |
| Default T14 = 3 h; R★ = M★ = 1 in batman/phoebe | see SCI-016 | D (inactive) | — |
| v1 Torres-2010 mass / Teff-scaling radius | v1 only, present in pilot outputs | D | SCI-003. Removed from v2 ✔ |

---

## 6. Numerical and statistical issues

* **Likelihood.** It is a celerite2 GP marginal on ppt flux, with diagonal σ_i² + s_sector². This is
  correct.
* **ρ★ prior on a derived quantity.** In the 1-planet model ρ★ is a deterministic function of
  (T14, b, k, P), and the prior is added as a Potential with no Jacobian. This is a legitimate
  modelling choice. The effective prior on ρ★ is then (implied prior from log-U T14, U b_frac,
  log-U k) × N(ρ★). Because the importance reweighting in `shape.density_test` divides out only
  the Gaussian factor, its "likelihood-only" ρ★ is conditional on that implied prior. It is not
  prior-free. *Suggest stating this in Methods.*
* **z_ρ reweighting.** It is checked in a Gaussian toy: it recovers the likelihood mean (2.00 vs
  2.00 ± 0.02, passing test). Its ESS guard of 100 is sensible.
* **Odd/even (SCI-007, *Requires verification*).**
  * The test uses white-noise errors only, with no red-noise inflation. On correlated residuals
    this overstates significance.
  * It runs on GP-detrended data from a joint fit with a common depth. The GP (ρ_GP ≥ 1.5 T14)
    can absorb part of an odd/even difference, which would understate it.
  * The net direction is unknown. Testing it needs an injection through the full MCMC, which was
    not run.
* **Uncertainty propagation.**
  * In the derived parameters, R★ is drawn independently of the ρ★ posterior, although the ρ★
    prior came partly from the same R★. Its covariance is ignored. Expected effect: small, because
    R_p ∝ k R★ and k is light-curve dominated.
  * The catalogue ρ★ error ignores the M–R covariance. TIC masses and radii both depend on
    T_eff, with errors that add coherently in M/R³. Quadrature therefore probably underestimates
    σ_ρ (*Suspected*; can be checked against isochrone samples).
* **Eccentric mode.** The T14 → a/R★ inversion uses the circular relation a² sin² i = a² − b². It
  should use b scaled by (1−e²)/(1+e sin ω) (Winn 2010 eq. 7). This is self-consistent as a
  reparameterisation, because `KeplerianOrbit` uses the exact geometry. However, the reported
  `t14_hr` is not the model's duration when e > 0, and the implied prior changes. Low; eccentric
  mode is off by default.
* **Sampler speed.** About 400 leapfrog steps per iteration (`SESSION_LOG.md`). The proposed
  `gp_prior="window"` fix is untested; the rerun is pending your go-ahead.
* **Optimiser.** A failed MAP falls back to the prior initial point with a warning. That is not
  silent, but the fallback is not recorded in the output metadata.
* **Reproducibility (SCI-013, Medium, Confirmed).**
  * `requirements.txt` is unpinned, and two requirements contradict the code: `arviz>=0.16`,
    although the code needs ArviZ ≥ 1 (DataTree), and `pymc>=5`, although the environment runs
    6.0.1.
  * There is no `environment.yml` or lock file, and no CI.
  * The output metadata records only `tess_pipeline_version` (2.0.0.dev0). It does not record the
    git commit, dependency versions, priors, the archive file used, or whether the MAP step
    succeeded.
  * v1 sampling was unseeded. v2 uses seed 42, which is reproducible on a given stack.
  * Consequence: an exported v2 result cannot be traced to the exact code and configuration.

---

## 7. Data provenance issues

* **Mixed-source stellar parameters (SCI-008, Medium, Confirmed in code).**
  * `characterize_star` adopts each parameter independently from TIC → Gaia → SIMBAD
    (`stellar.py:82-94`). R★ and M★, and hence ρ★, can come from different analyses. When the TIC
    radius has no error, line 93 swaps in the Gaia FLAME radius but keeps the TIC mass.
  * SIMBAD values are chosen by "latest year" from a 3″ cone (`stellar.py:507-585`), which can
    mix objects and papers.
  * TIC [M/H] is read as `MH`/`feh`, but the VizieR column is `[M/H]`, so [Fe/H] falls back to
    SIMBAD or Gaia GSP-Phot. The pilot metadata for TOI-1179 shows `feh_source: Gaia`.
  * GSP-Phot [M/H] has known biases (Andrae et al. 2023) and feeds the isochrone fit.
  * *Recommendation:* take R★, M★ (and T_eff, log g) as one set from a single source, and record
    the set.
* **Catalogue reference values are not always self-consistent.** For TOI-1060.01, the TOI-table
  T_eq is 619 K (S = 24.4 S⊕), but its own P = 2.07 d, R★ = 1.14 R☉ and T_eff = 5688 K imply
  about 1650 K. The pipeline's 1690 K is the consistent value. **Do not use `pl_eqt`/`pl_insol`
  from the TOI table as validation references.**
* **TOI-table values are SPOC/TOI quick-look values, not literature solutions.** Every "reference"
  in Section 8 is labelled accordingly. The archive export date (2026-06-28) is recorded in the
  file name but is not written to the outputs.
* **Gaia epoch (SCI-014, Low, Requires verification).**
  * The cone search uses the archive ra/dec with no proper-motion propagation to epoch 2016.0.
  * If those positions were J2000, TOI-2605.01 (9.5″ offset) could never match, and 7 APCs
    (> 2.5″) would be at risk.
  * However, the logged TOI-1179 match separation (0.007″ against 0.245″ expected for J2000)
    suggests the archive positions are already near the Gaia epoch.
  * Verify with one network query for TOI-2605.01 before the production run.
* **SIMBAD fields (Requires verification).** `Simbad.add_votable_fields` is called on the global
  class for every target. In a batch process, repeated calls may raise. A broad `except` turns
  that into "no SIMBAD data" for later targets, so provenance would depend on batch order.
  Not testable offline.
* **Multiple planets / FP signals:** see SCI-002.

---

## 8. Benchmark validation

There are no RV data, so planet masses, bulk densities and K cannot be benchmarked. No confirmed
hot Jupiter, multi-planet or eccentric system exists in the pipeline outputs. Those benchmark
classes are **not available**. The only multi-signal or eccentric evidence is the v2 synthetic
injection reported in `SESSION_LOG.md` §7, which was not re-run here.

The table compares the TOI table, the v1 pipeline and my independent recomputation from the
pipeline posterior samples with astropy constants (`audit/results/04_benchmark.csv`). The
independent column tests the arithmetic; the "√depth·R★" note tests the depth → radius chain.

| Target | Parameter | TOI table | Pipeline (v1) | Independent | Discrepancy / note |
|---|---|---|---|---|---|
| TOI-1179.01 | R★ (R☉) | 0.78 | 0.775 ± 0.037 (TIC) | input | ✔ |
| | M★ (M☉) | — | 0.81 (TIC) | input | — |
| | ρ★ (g cm⁻³) | — | 1.43 +0.37/−0.22 | 1.43 +0.37/−0.22 | prior 2.45 ± 0.43 → z = −2.4 |
| | R_p (R⊕) | **8.67** | **5.06 +0.35/−0.32** | 5.05 +0.35/−0.32 | √depth·R★ = 4.53. **TOI vs pipeline: 3.6 R⊕** |
| | a (AU) | — | 0.0178 | 0.0178 | ✔ |
| | T_eq (K) | 1715 | 1570 +58/−65 | 1570 | follows from a/R★ (low ρ★) |
| TOI-121.01 | R_p (R⊕) | 15.4 | 14.7 ± 0.6 | 14.7 ± 0.6 | 1.2σ from TOI |
| | ρ★ | — | 0.98 +0.05/−0.07 | same | prior 0.87 ± 0.14 ✔ |
| | T_eq (K) | 928 | 908 ± 27 | 908 | ✔ |
| TOI-1060.01 | R_p (R⊕) | 3.9 | 4.75 +5.7/−1.4 | 4.73 +5.8/−1.3 | V-shaped, Pr(graz) = 0.61; radius unconstrained |
| | T_eq (K) | **619** | **1690 +110/−85** | 1690 | **TOI value inconsistent (Section 7); pipeline correct** |
| TOI-1012.01 | R_p (R⊕) | 24.8 | 101 +33/−49 | 101 +33/−49 | grazing, k against the 0.5 bound (SCI-006) |
| | a/R★ | — | 1.73 ± 0.10 | 1.73 | a/R★ < 2: implausible for a planet; EB-like |
| TOI-1085.01 | M★ (M☉) | — | 1.11 (**Torres scaling**) | input | invented input (SCI-003) |
| | ρ★ | — | 0.210 ± 0.006 | same | prior 0.755 (10 per cent width assumed) |
| | R_p (R⊕) | 14.9 | 15.6 ± 0.06 | 15.6 | R★ has no error, so σ(R_p) is too small |

Across all 20 completed pilot fits:
* a/R★ agrees to 3×10⁻⁴;
* T_eq agrees to 0.2 per cent;
* R_p agrees to ≤ 0.7 per cent. The exception is TOI-1149.01 (9 per cent): a non-converged fit
  whose huge R★ error makes the median of the product differ from the product of the medians.

**Conclusion.** The derived-parameter code is correct. The differences from the TOI table come
from different inputs, priors and models (b–ρ★ degeneracy, prior bounds, invented stellar inputs),
not from arithmetic.

**Earliest divergence:**
* **TOI-1179.01:** the transit fit. The posterior b = 0.89 with ρ★ pulled 2.4σ below the K-dwarf
  prior, against a SPOC solution with k ≈ 0.10.
* **TOI-1085.01 and TOI-1039.01:** the stellar characterisation.

---

## 9. Recommended corrections (prioritised; P1 status in Section 12)

| Priority | ID | Change | Files | Recompute |
|---|---|---|---|---|
| P1 | SCI-001 | Occultation test on un-flattened PDCSAP windows at phase 0.5 (and a free-phase scan); or mask phase 0.5 when flattening | `vetting/__init__.py`, `vetting/lightcurve_tests.py`, `data/preprocess.py` | all dispositions |
| P1 | SCI-002 | Propagate `toi` end-to-end; tabulate per TOI; decide FP/FA handling | `nasa_archive.py`, `period.py`, `inference.py`, `vetting/__init__.py`, `scripts/collect_results.py` | 5 hosts; tables |
| P1 | SCI-005 | Dispersed chain starts (`jitter+adapt_full` or multi-MAP) + bimodality report | `transit_model.py` | all fits |
| P1 | SCI-006 | Raise the k bound (or grazing reparameterisation) + prior-boundary flag | `transit_model.py`, `vetting/shape.py` | grazing/EB-like fits |
| P1 | SCI-009 | `-J 0-479`; per-TOI bookkeeping for TOI-2227 | `pbs_query/run_apc_array.pbs`, `run_apc.py` | — |
| P1 | SCI-003 | Stop quoting v1 numbers as results; caveat TOI-1179.01 in the abstract | `manuscript/sections/00_abstract.tex`, `A1_pilot_v1.tex`, `collect_results.py` (exclude invented-input and divergent fits) | tables |
| P2 | SCI-004 | Correct the split-normal normalisation (model + reweighting together) | `transit_model.py`, `vetting/shape.py` | isochrone runs |
| P2 | SCI-008 | Single-source stellar parameter set; parse TIC `[M/H]`; deterministic SIMBAD choice | `catalogs/stellar.py` | ρ★ priors |
| P2 | SCI-010 | Per-target period range; handling of the 4 period-less APCs | `period.py` | ~30 targets |
| P2 | SCI-013 | Pin the environment (`environment.yml` / lock); write git commit, dependency versions, priors and archive file into metadata; CI | repo root, `analysis/session.py` | — |
| P3 | SCI-007 | Red-noise-aware odd/even; injection test through the full fit | `vetting/lightcurve_tests.py` | — |
| P3 | SCI-012, SCI-016, SCI-014, 52.91572 | Fail-closed convergence + ESS_tail; no silent T14 default; Gaia epoch check; use `RHO_CONST` | various | — |

Each fix comes with a regression test. Four of these already exist as `xfail(strict=True)` in
`audit/tests/`. After approval I would apply the P1 items one at a time, convert the matching
xfail tests to normal tests, and re-run the production suite plus the audit suite. The v2
real-data check on TOI-1179/121/1060 should come after the P1 fixes. It needs downloads, so I'll
ask first.

---

## 10. Remaining uncertainties (need data, compute or your judgement)

1. **TOI-1179.01's radius.** The pipeline gives 5.1 R⊕ (b = 0.89, ρ★ 2.4σ below the prior); the
   TOI table gives 8.7 R⊕. Which is right depends on the v2 un-flattened fit and on
   high-resolution imaging. The abstract's hot-Neptune-desert sentence should be conditional
   until then.
2. **Odd/even significance under red noise (SCI-007).** Needs an MCMC injection test.
3. **Gaia coordinate epoch (SCI-014) and SIMBAD batch behaviour.** Each needs one network query.
4. **Isochrone path.** It has never run on this machine (no `mesa.h5`), so SCI-004 is latent and
   the isochrone outputs are unvalidated.
5. **Disposition thresholds are uncalibrated** (stated in the paper). Calibration needs the
   CP/KP-versus-FP control samples (plan Phase 5).
6. **The v2 sampler cost** (about 400 leapfrog steps) and the effect of the `window` GP prior are
   untested.
7. **Policy decisions for you:**
   * Should FP/FA TOIs on an APC host be fitted?
   * k bound versus grazing reparameterisation?
   * Keep Appendix A as a v1 post-mortem, or drop it?

---

## 11. Final scientific reliability assessment

| Component | Assessment | Basis |
|---|---|---|
| v1 pilot outputs (`runs/pilot_v1`) and the numbers quoted from them | **Unreliable** | SCI-003 (invented stellar inputs, frozen chain, divergent fits classified, prior-truncated radii) |
| v2 derived-parameter arithmetic (a, a/R★, R_p, T_eq, S, p_grazing) | **Validated** (within its domain: circular orbits, the stated conventions) | Benchmarks to ≤ 0.1 per cent, Earth–Sun identity test, Kepler test |
| v2 transit + GP model | **Not yet validated** | One synthetic injection (not re-run); no real-data run; SCI-004/005/006 open |
| v2 vetting / dispositions | **Unreliable as implemented** | SCI-001 (systematic EB false negatives), SCI-002 (wrong-TOI attribution) |
| v2 stellar characterisation | **Conditionally reliable** | Reliable when TIC R★ and M★ with errors come from one source; mixed-source and isochrone paths unverified (SCI-008, SCI-004) |
| Pipeline as a whole | **Not yet validated** | The existing tests pass, but that does not validate the science outputs |

---

## 12. Fix log (P1, applied 9 Dec 2026 after approval; uncommitted)

Test suites after the fixes:
* `pytest -q`: 81 passed, 1 skipped (it was 62 + 1). The 19 new tests are regression tests for
  the fixes below.
* `audit/tests`: 9 passed, 1 xfail. The xfail is SCI-004 (P2, not yet fixed).

No result files, data or manuscript files were changed.

**SCI-001 (fixed).** `secondary_eclipse_test` now fits a quadratic baseline and a box together
to each predicted event, within ±2 T14 and on normalised, un-flattened flux. Event depths are
combined by inverse variance, and the error is inflated by the event-to-event scatter.
`run_vetting` passes `results.lightcurve_raw` (stitched PDCSAP, per-sector normalised). It falls
back to the flattened curve, with a warning, only if the raw curve is missing, and records which
input was used in `secondary["input"]`.
* **Recovery:** a 2000-ppm eclipse is recovered at 99–100 per cent for T14 = 1.5–8 h. Before the
  fix it was 29–55 per cent.
* **Variability:** with no eclipse injected, the phase-0.5 |SNR| stays below 1 under sinusoidal
  variability with P_rot = 0.6–5 d, including P_rot = P_orb.
* **Rejected alternative:** I first tried also masking phase 0.5 during flattening. Under the same
  variability it produced spurious secondaries at SNR 11–30 (`audit/scripts/05_sci001_false_secondary.py`),
  so I reverted it. `preprocess.py` is unchanged.
* **Cost:** up to 40 s for 30–60 sectors.
* **Limitation:** only circular-orbit phase 0.5 enters the EB rule. `max_snr` / `phase_max_snr`
  scan phases 0.2–0.8 but are reported only.
* **Files:** `vetting/lightcurve_tests.py`, `vetting/__init__.py`.
* **Tests:** `tests/test_v2_science.py::test_secondary_*`, `::test_vetting_secondary_uses_unflattened_curve`.

**SCI-002 (fixed, except the FP/FA policy).**
* `query_archive_all` now orders signals APC → CP/KP/PC → FA/FP (a stable sort after the
  per-TOI variant ranking). Planet 0 is the APC on all 480 hosts.
* `collect_results.py` writes one row per APC TOI, so TOI-2227.02 is now tabulated. It matches
  each row to its fitted signal by the TOI recorded in vetting, then by the one in detections,
  then (v1 outputs) by a unique period within 1 per cent. Rows with no match get status
  `apc_not_matched`, shown as "NM" in Table 3. The table records `planet_index` and `toi_match`.
* On `runs/pilot_v1` the output tables are identical to before, apart from the Table 3 caption.
  No completed pilot fit has a second signal.
* **FP/FA policy (your decision: drop them).** TFOPWG FP and FA signals on an APC host are no
  longer fitted, so they cannot constrain the shared ρ★. Their transits are masked instead:
  * from the TLS refinement and the blind search, at ±T14 (wider than the usual ±0.75 T14, to
    absorb ephemeris drift), so the search cannot pick them up again;
  * from the fit windows, at ±T14 (`build_fit_data(exclude_ephemerides=...)`);
  * from the occultation test, at ±T14.

  They stay in the flattening mask. They are recorded in `metadata.excluded_catalogue_signals` and
  `metadata.fit.excluded_signals_masked`.
  * **Affected:** 1 of 480 hosts, TIC 95122849 (TOI-5478.02, FP).
  * **Files:** `analysis/stages/period.py`, `analysis/stages/inference.py`, `data/windows.py`,
    `vetting/__init__.py`.
  * **Tests:** `tests/test_fp_exclusion.py`.
* **Files:** `catalogs/nasa_archive.py`, `scripts/collect_results.py`.
* **Tests:** `tests/test_apc_attribution.py`, `audit/tests::test_apc_signal_is_planet_zero`.

**SCI-005 (fixed: local over-dispersion).**
* `run_transit_fit(init_dispersion=2.0)` calls `dispersed_inits`. Chain 0 starts at the MAP.
  Every other chain starts at MAP + N(0, (2 σ_i)²) in unconstrained space.
* σ_i = 1/√H_ii comes from central differences of the analytic gradient. celerite2's op has no
  second derivative, so the analytic Hessian failed on the real model. The full-model check
  caught that, after the toy test had passed.
* Draws with non-finite logp are redrawn. A parameter with no positive curvature is not
  perturbed. If the curvature cannot be computed at all, every chain starts at the MAP, never
  with blind jitter.
* On the synthetic exoplanet + GP model (`audit/scripts/06_sci005_chain_starts.py`):
  * The 4 starts are distinct, about 2σ apart (period ±1e-4 d, b_frac 0.02–0.10).
  * Preparing the starts took 54 s.
  * A 200/200 NUTS run recovered the injected values within 1σ, except b (1σ).
* **Limitation:** this is a local dispersion. It makes R̂ sensitive to poor mixing near the mode,
  but it will not find a distant grazing mode. A multi-start MAP at b_frac ≈ 0.95 would be the
  next step. `init_dispersion=0` restores the old behaviour.
* **Files:** `inference/transit_model.py`.
* **Tests:** `tests/test_chain_inits.py`.

**SCI-009 (fixed).** The documented range is now `qsub -J 0-479`, and `--index` is documented as
counting unique TICs. An out-of-range `--index` exits with code 2 and a message, not an
`IndexError`.

**SCI-006 (fixed; your choice: raise the bound).** The k prior is now log-uniform on
[`K_MIN`, `K_MAX`] = [0.005, 1]; it was [0.005, 0.5].
* **Initial value:** k now starts at √depth, clipped to ≤ 0.95 instead of 0.45. The input depth
  is clipped to ≤ 0.9 instead of 0.2.
* **Light-curve check:** exoplanet's light curve matches batman to within 0.01 ppm for k = 0.1–1
  and b up to 0.99 (1 + k) (`audit/scripts/07_sci006_large_k_lightcurve.py`).
* **Grazing check:** for an injected grazing eclipse with k = 0.6 and b = 1.2 (78 500 ppm), the
  staged MAP gives k = 0.566, b = 1.16 (`audit/scripts/08_sci006_grazing_map.py`). That lies on
  the grazing k–b degeneracy and away from both edges; the old bound would have capped k at 0.5.
* **New diagnostic:** `grazing_stats` reports `frac_k_near_bound`, the posterior fraction within
  10 per cent of either edge. The disposition adds the flag `k_at_prior_bound` when this exceeds
  5 per cent. The flag does not change the class.
* **Not covered:** a companion larger than the star (k > 1) is still excluded. The deepest APC
  (TOI-7388.01, 77 per cent) needs k ≈ 0.9, which is inside the new support.
* **Not run:** no MCMC on the grazing case. Whether the full posterior of the k–b degeneracy is
  well sampled at k ~ 1 should be checked on real targets.
* **Files:** `inference/transit_model.py`, `vetting/shape.py`, `vetting/disposition.py`.
* **Tests:** `tests/test_k_bound.py`.

**SCI-003 (addressed; your choice: keep Appendix A as a v1 post-mortem).** Manuscript sources were
edited; `main.pdf` was not overwritten. A preview built in a scratch copy is at
`audit/results/manuscript_preview_2026-12-09.pdf`. It builds cleanly, with no undefined references.
* **Appendix A:**
  * It is retitled "a post-mortem" and opens by saying that its numbers are not results.
  * A new subsection, §"Why the v1 parameters are not results", covers:
    * the invented stellar inputs: TOI-1039.01, 1085.01, 1114.01 and 1149.01, the hosts in the
      appendix's 19-target set;
    * the frozen chain of TOI-1094.01;
    * divergent fits: 1124.01 (139), 1012.01 (13), 1123.01 (13), 1060.01 (5), 121.01 (1);
    * k ≤ 0.5 truncation: 1012.01, 1123.01, 1124.01 (15–16 per cent of samples at k > 0.45);
    * identical chain starts and the lack of vetting.
  * The class-P/G text and density text are caveated:
    * TOI-1085.01's z_ρ is "not interpretable";
    * TOI-1114.01's radius is not meaningful;
    * the 46–205 R⊕ radii and the 8/16 grazing fraction are not measurements;
    * TOI-1179.01's desert placement is called "not secure" (b = 0.89, ρ★ 2.4σ below the prior,
      TOI radius 8.7 R⊕).
* **Abstract:** the TOI-1179.01 hot-Neptune-desert claim is replaced by a TODO conditional on
  the v2 fit. The pilot is described as a post-mortem.
* **§4 Results:** the pilot grazing fraction and TOI-1179.01 now carry the same caveats.
* **§5 Discussion:** notes that the k bound was raised to 1.
* **§3 Method**, brought into line with the fixed code:
  * the k prior is now U(ln 0.005, ln 1);
  * the flattened curve is no longer used for vetting;
  * the local-baseline occultation test;
  * dispersed chain starts;
  * the masking of FP/FA signals;
  * the `k_at_prior_bound` flag.
* **`collect_results.py`:** new columns `st_invented`, `divergent` and `usable` (converged, no
  divergences, measured stellar inputs). The summary lists them: 7 pilot fits are usable.
  Morphological classes are unchanged, so the v1 post-mortem tables still reproduce. Test:
  `test_apc_attribution.py::test_classify_marks_invented_and_divergent_fits_unusable`.
* **Not changed:** `manuscript/tables/*` and figures. They still show v1 values, which is what
  the post-mortem documents. The appendix's 19-target set differs from the 23 run directories in
  `runs/pilot_v1`. Regenerating the tables for 23 targets (your original task 3) is still open.

**Recompute needed:** every v2 disposition (SCI-001), and every v2 fit (SCI-005). No v2 outputs
exist yet, so nothing already produced is invalidated.

### SCI-013 (partial) and prerequisites P0.2–P0.5 — applied 31 Dec 2026; uncommitted

Requested as the prerequisites of the approved research direction
(`publication_strategy/07_computational_implementation_plan.md`, Section 1).

* **P0.2 install.** `pip install -e . --no-deps` in the local `exo_model` env, so
  `tess_pipeline` imports without `PYTHONPATH=src`. `pbs_query/run_apc_array.pbs` now stops with a
  clear message if the package is not importable. **The cluster env is not yet installed.**
* **P0.3 pinning.** `environment.lock.yml` (exact versions of the local env that passed the
  suite). Lower bounds in `requirements.txt` and `pyproject.toml` corrected to match the code:
  `pymc>=6.0,<7`, `arviz>=1.0,<2`, `exoplanet>=0.6`, `celerite2>=0.3`. No CI yet.
* **P0.4 provenance.** New `utils/provenance.py`; every `*_metadata.json` gains
  `"provenance"`: git commit, dirty flag, branch, Python, host, 17 package versions, and the TOI
  table (path, size, mtime, SHA-256). `build_model` records every prior as set for the target
  (`info["priors"]`), written to `metadata["fit"]["priors"]` with the sampler settings
  (`metadata["fit"]["sampler"]`). No scientific assumption changed.
* **P0.5 progress.** `SamplerProgress`, a `pm.sample` callback, logs each chain every 10 per cent of
  tune + draws with post-tuning divergences and elapsed time. Checked with parallel NUTS (2 cores).
  Passing a callback disables only nutpie, which the pipeline never used (`init="adapt_full"`).
* **Tests:** `tests/test_provenance.py` (5). Suite: 93 passed, 1 skipped; audit suite 9 passed,
  1 xfailed (SCI-004).

### TIC lookup order — applied 31 Dec 2026 on request; uncommitted

* **Problem.** During the Dec 2026 CDS outage all five VizieR mirrors failed, two by 60 s timeouts,
  so each target lost ~2.5 min before the MAST fallback. A failed TIC lookup was also repeated
  by `query_gaia` and by `characterize_star`.
* **Change.** New `catalogs.stellar.query_tic`: MAST first (it serves the TIC itself), VizieR
  IV/39/tic82 only as fallback, per-mirror timeout `VIZIER_TIMEOUT = 15` s. `StellarStage` records
  that the lookup was tried and passes `{}` instead of `None` after a failure, so it is not
  repeated.
* **Effect on results.** Same TIC v8.2 values. Differences: the provenance label is "MAST TIC v8.2"
  rather than VizieR's per-parameter source columns, and MAST also supplies the TIC luminosity.
  Neither changes R★, M★, T_eff or log g. In practice MAST was already the source while CDS was
  down.
* **Check.** Live lookup for TIC 148914726: 3.7 s (was ~140 s). Tests: `tests/test_tic_source_order.py`
  (4); three existing stellar tests now stub MAST so the VizieR mock stays their TIC source.

---

### References

* Agol, Luger & Foreman-Mackey 2020, AJ 159, 123 — doi:10.3847/1538-3881/ab4fee
* Andrae et al. 2023, A&A 674, A27 (GSP-Phot) — doi:10.1051/0004-6361/202243462
* Cowan & Agol 2011, ApJ 729, 54 — doi:10.1088/0004-637X/729/1/54
* Foreman-Mackey et al. 2021, JOSS 6, 3285 (exoplanet) — doi:10.21105/joss.03285
* Gelman & Rubin 1992, Statistical Science 7, 457 — doi:10.1214/ss/1177011136
* Hippke & Heller 2019, A&A 623, A39 (TLS) — doi:10.1051/0004-6361/201834672
* Kipping 2013a, MNRAS 435, 2152 (q1, q2) — doi:10.1093/mnras/stt1435
* Kipping 2013b, MNRAS 434, L51 (eccentricity prior) — doi:10.1093/mnrasl/slt075
* Lindegren et al. 2021, A&A 649, A4 (parallax zero point) — doi:10.1051/0004-6361/202039653
* Prša et al. 2016, AJ 152, 41 (IAU 2015 B3) — doi:10.3847/0004-6256/152/2/41
* Seager & Mallén-Ornelas 2003, ApJ 585, 1038 — doi:10.1086/346105
* Stassun et al. 2019, AJ 158, 138 (TIC v8) — doi:10.3847/1538-3881/ab3467
* Vehtari et al. 2021, Bayesian Analysis 16, 667 (R̂) — doi:10.1214/20-BA1221
* Winn 2010, "Transits and Occultations", arXiv:1001.2010
* PyMC `sample` init options — https://www.pymc.io/projects/docs/en/stable/api/generated/pymc.sample.html
