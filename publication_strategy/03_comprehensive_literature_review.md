# 03 — Comprehensive literature review

*31 December 2026.*

## 0. Method and access limitations (read first)

* **Search:** four parallel searches (TOI catalogue / APC-specific work; vetting and Gaia
  diagnostics; transit methodology and the Neptunian desert; journal policies) using arXiv
  (abstract pages and API), Crossref DOI records, journal and official documentation pages, and
  web search to locate identifiers.
* **Verification standard:** a paper is listed only if its title, authors, year and identifier
  were confirmed on an arXiv abstract page or a Crossref DOI record during this assessment. The
  papers that decide novelty (arXiv:2607.08132, 2207.12522, 2607.23781, 2610.42009, 2611.03019,
  2502.09790) were re-opened independently, and the APC definition in Beleznay & Kunimoto (2022)
  was quoted from the paper's HTML full text.
* **Not available:** the NASA ADS interface (JavaScript-only; not machine-readable here). **No ADS
  bibcode in this document was verified**; bibcodes must be added from ADS before submission.
  aanda.org pages were blocked by a CAPTCHA.
* **Summaries** paraphrase abstracts (and, where stated, full text). Numbers are quoted only where
  the source states them. "Relevance" and "Extension" are this assessment's judgement.
* **Peer-review status:** "PR" = journal record in Crossref; "Preprint" = arXiv only.
* **Coverage gaps:** conference proceedings, theses and AAS Research Notes are under-sampled; one
  possibly relevant proceedings paper ("Vetting TESS Exoplanet Candidates with TRICERATOPS and
  LEO-Vetter", ASP Conf. Ser. 540, 33, DOI 10.26624/hjel9884) was **not opened**.
* **Bibliography defect found in the project:** `manuscript/references.bib` key `gilbert2022`
  carries the title "Flexible modeling of planet transits…" for AJ 164, 92. Crossref shows AJ 164,
  92 is Gilbert, MacDougall & Petigura (2022), "Implicit Biases in Transit Models Using Stellar
  Pseudo Density" (DOI 10.3847/1538-3881/ac7f2f). The grazing/umbrella-sampling paper the text
  intends is Gilbert (2022), AJ 163, 111 (DOI 10.3847/1538-3881/ac45f4). Both should be cited
  correctly.

The full comparison table is `04_literature_comparison_matrix.csv`; BibTeX in `references.bib`.

---

## 1. What an APC is, and how the community treats the class

* **No published, official definition of the APC criteria exists.** The TOI catalogue paper
  (Guerrero et al. 2021, ApJS 254, 39; PR) defines CP, KP, FA, FP TFOPWG dispositions but not
  APC. The NASA Exoplanet Archive and MIT TEV pages give only the label ("ambiguous planetary
  candidate"); the ExoFOP help page does not define it.
* **The only citable working definition**: Beleznay & Kunimoto (2022, MNRAS 516, 75; PR), §2.2.1:
  "ambiguous planet candidate (APC; highly likely but not confirmed false positive)". For their
  hot-Jupiter occurrence rates they treat APCs as false positives, "which is the most likely
  interpretation", and test the opposite assumption as a variation; they note that the only two
  RUWE > 1.4 hosts in their sample were already APC or FP.
* **How APCs are handled downstream — inconsistently:**
  * treated as FPs (Beleznay & Kunimoto 2022);
  * excluded with FP/FA from a hot-Jupiter companion-rate sample (Sha et al. 2026, AJ 172, 183; PR);
  * excluded as unlabelled from ExoMiner++ training/evaluation (Valizadegan et al. 2025, AJ 170,
    287; PR);
  * **kept** with PC/CP in the PLATO LOPS2 target characterisation, while noting "a considerable
    fraction of APC entries could likely turn out as false positives" (Nascimbeni et al. 2025,
    A&A 694, A313; PR).
* **Why a signal becomes an APC:** Munavar Hussain & Kunimoto (2025, AJ 169, 91; PR) report three
  TOIs dispositioned APC because of a suspected secondary eclipse — direct evidence that the label
  often encodes an EB suspicion.
* **The only APC-specific study:** Khan et al. (2026, arXiv:2607.08132; preprint, 9 Jul 2026):
  visual LATTE diagnostics (centroids, background, nearby stars, pixel light curves) of the 268
  2-min-cadence APCs out of 373; 258 fail, and nine (abstract) or ten (body) survive. No transit
  modelling, Gaia binarity/blend analysis, density test, calibration or FPP.

**Assessment:** a homogeneous, quantitative and *calibrated* analysis of the APC class has not
been published (caveat: ADS not queried directly; grey literature under-sampled).

## 2. Uniform re-vetting and re-analysis of TOIs (closest prior art)

* **TESS Triple-9 I and II** (Cacciapuoti et al. 2022, MNRAS 513, 102; Magliano et al. 2023,
  MNRAS 521, 3749; PR): DAVE + citizen-science vetting of ~2000 TOIs; 144 + 142 FP and 146 + 105
  potential FP. Direct precedent; cross-match their labels with APCs.
* **Magliano et al. 2023** (MNRAS 519, 1562; PR): hot Neptunes (P ≤ 4 d, 3–5 R⊕), DAVE →
  TRICERATOPS with juliet fits; 18 with FPP < 50 per cent, 2 validated.
* **Giacalone et al. 2021** (AJ 161, 24; PR): TRICERATOPS on 384 TOIs; thresholds calibrated on 68
  labelled TOIs; 12 validated, 125 likely planets, 52 likely nearby FPs. Also Giacalone et al. 2022
  (AJ 163, 99) and the **VaTEST** series (Mistry et al. 2023a, MNRAS 521, 1066; 2023b, AJ 166, 9;
  2024, PASA 41, e030).
* **Kunimoto et al. 2025, LEO-Vetter** (AJ 170, 280; PR): automated flux- and pixel-level vetting
  with measured completeness (91 per cent) and reliability (97 per cent) *against noise false
  positives*; astrophysical-FP reliability is not quantified there.
* **Tschudi 2026** (arXiv:2607.23781; preprint, resubmitted to AJ): uniform search+vetting of 461
  M-dwarf TOI hosts calibrated on TFOPWG labels: 95.1 per cent recovery of confirmed planets, only 2
  of 24 retired FP/FA pass. **The best methodological model for calibration.**
* **Hotnisky et al. 2026, COUNTESS I** (ApJS 286, 42; PR): uniform vetting in the northern CVZ with
  homogeneous Gaia DR3 stellar parameters.
* **MacDougall et al. 2023, TKS XV** (AJ 166, 33; PR): homogeneous fits of 108 TOI planets reduced
  the median Rp/R★ uncertainty from 8.8 to 3.0 per cent; their full text quotes a resolved
  false-positive rate among TOIs of ~20–30 per cent.
* **Collier et al. 2026** (arXiv:2608.21560; preprint): 72 per cent of contrast-curve-dependent
  validations fail without high-resolution imaging — a limit on any imaging-free re-analysis.
* **Pagés Navarrete 2026a** (arXiv:2610.42009; preprint): ≥ 42 per cent of 145 TFOP false positives
  examined at pixel level are blends with a source more than one TESS pixel away; a CNN's AUC drops
  from 0.97 (catalogued-EB negatives) to 0.50 (real TFOP FPs). Implication: light-curve-only
  vetting is weak against real false positives.
* **Pagés Navarrete 2026b** (arXiv:2611.03019; preprint, submitted to MNRAS): re-analysis of 187
  long-period/period-less TOIs; example of current "targeted TOI re-analysis" papers.

## 3. Vetting methodology

* **Rule-based with measured performance:** Kepler Robovetter (Coughlin et al. 2016, ApJS 224, 12;
  Thompson et al. 2018, ApJS 235, 38: completeness/reliability measured by injection, inversion,
  scrambling; reliability drops to ~50 per cent at low S/N and long P). Data Validation (Twicken
  et al. 2018, PASP 130, 064502; Li et al. 2019, PASP 131, 024506) defines the odd/even,
  secondary-eclipse and difference-image centroid tests also used by SPOC DV for TESS. DAVE
  (Kostov et al. 2019, AJ 157, 124).
* **Probabilistic FPP:** VESPA (Morton 2012, ApJ 761, 6; Morton et al. 2016, ApJ 822, 86), Morton &
  Johnson 2011 (ApJ 738, 170), TRICERATOPS (Giacalone et al. 2021) and TRICERATOPS+ multicolour
  (Gomez Barrientos et al. 2025, AJ 170, 148), PASTIS (Díaz et al. 2014, MNRAS 441, 983; Santerne
  et al. 2015, MNRAS 451, 2337). **Key limit (Díaz et al. 2014):** photometry-only model comparison
  is strongly decisive only above transit S/N ≈ 50 (planet case). MOLUSC (Wood et al. 2021, AJ 162,
  128) turns RUWE + imaging + RV into companion limits.
* **Machine learning:** Astronet (Shallue & Vanderburg 2018, AJ 155, 94), Astronet-Triage (Yu et al.
  2019, AJ 158, 25; vetting-mode average precision only 69.3 per cent), v2 (Tey et al. 2023, AJ 165,
  95), ExoMiner (Valizadegan et al. 2022, ApJ 926, 120; 2023, AJ 166, 28), ExoMiner++ (2025; TESS
  labels "noisier and more ambiguous"). Label-leakage warning: a Zenodo report (Arce Alfaro 2026;
  not peer-reviewed) finds ExoFOP comment text restates the disposition in 47.9 per cent of rows.
* **EB/blend contamination rates:** Santerne et al. 2012 (A&A 545, A76; Kepler close-in giant FP rate
  34.8 ± 6.5 per cent by RV), Fressin et al. 2013 (ApJ 766, 81; 17.7 per cent for giants), Sullivan
  et al. 2015 (ApJ 809, 77; TESS astrophysical FPs comparable in number to planets), Bryson et al.
  2013 (PASP 125, 889; centroid/difference-image localisation), Higgins & Bell 2023 (AJ 165, 141;
  TESS-Localize pixel-level source localisation). Prša et al. 2022 (ApJS 258, 16): 4584 TESS EBs.
* **Gaia diagnostics:** astrometric solutions (Lindegren et al. 2018, A&A 616, A2; 2021, A&A 649,
  A2); RUWE interpretation (Belokurov et al. 2020, MNRAS 496, 1922); RUWE tracks photocentre motion
  *within* 1.0–1.4, so a hard 1.4 cut is too coarse (Stassun & Torres 2021, ApJL 907, L33);
  sky-dependent single-star RUWE threshold and insensitivity to very short-period (EB) companions
  (Castro-Ginard et al. 2024, A&A 688, A1); Gaia photometric contamination vs separation and the
  complementary role of `ipd_frac_multi_peak` (Sullivan et al. 2025, AJ 169, 29); non-single-star
  catalogue (Gaia Collaboration, Arenou et al. 2023, A&A 674, A34); TOI companions (Ziegler et al.
  2020, AJ 159, 19, close binaries suppressed among TOI hosts; Mugrauer & Michel 2020/2021, Astron.
  Nachr. 341, 996 / 342, 840; Behmard et al. 2022, AJ 163, 160). TIC v8: Stassun et al. 2019 (AJ 158,
  138) — the Gaia→TESS relation is in the paper body and was not re-read here (the pipeline's
  implementation was checked numerically in the audit).
* **Light-curve stellar density / photoeccentric effect:** Seager & Mallén-Ornelas 2003 (ApJ 585,
  1038); Kipping 2010 (MNRAS 407, 301); Dawson & Johnson 2012 (ApJ 756, 122; a density mismatch can be
  eccentricity, not an FP); Sliski & Kipping 2014 (ApJ 788, 148; asterodensity profiling found a high
  FP rate for giant-star hosts); Van Eylen & Albrecht 2015 (ApJ 808, 126; σ_e ≈ 0.05 for small multis);
  **Gilbert, MacDougall & Petigura 2022 (AJ 164, 92): implicit biases of stellar-pseudo-density
  parameterisations — directly relevant to the pipeline's ln T14 + ρ★ potential design**;
  MacDougall, Gilbert & Petigura 2023 (AJ 166, 61): accurate photoeccentric modelling.

## 4. Transit-modelling methodology

* **Grazing degeneracy:** Gilbert 2022 (AJ 163, 111): umbrella sampling; at low-to-moderate S/N a
  significant fraction of the posterior can be grazing even for non-grazing planets. Espinoza 2018
  (RNAAS 2, 209): (r1, r2) b–k parameterisation. Kipping 2013 (MNRAS 435, 2152): q1, q2 limb
  darkening. Winn 2010 (arXiv:1001.2010; book chapter, venue not verified).
* **Software:** exoplanet (Foreman-Mackey et al. 2021, JOSS 6, 3285); Agol, Luger & Foreman-Mackey
  2020 (AJ 159, 123); starry (Luger et al. 2019, AJ 157, 64); celerite (Foreman-Mackey et al. 2017,
  AJ 154, 220) — celerite2 asks for that plus Foreman-Mackey 2018 (RNAAS 2, 31); PyMC (Abril-Pla et
  al. 2023, PeerJ CS 9, e1516); NUTS (Hoffman & Gelman 2014, JMLR 15, 1593); R̂ (Vehtari et al. 2021,
  Bayesian Anal. 16, 667); juliet (Espinoza et al. 2019, MNRAS 490, 2262); allesfitter (Günther &
  Daylan 2021, ApJS 254, 13); batman (Kreidberg 2015, PASP 127, 1161).
* **Detrending and GPs:** TLS (Hippke & Heller 2019, A&A 623, A39); Wōtan (Hippke et al. 2019, AJ
  158, 143); GP kernel choice biases transit parameters (Barros et al. 2020, A&A 634, A75); TLS 2.0
  with simultaneous GP (Hippke & Heller 2026, arXiv:2612.17665; preprint): pre-detrending absorbs
  signal — supports the project's un-flattened joint fit.
* **Limb darkening & ephemerides:** Patel & Espinoza 2022 (AJ 163, 228; empirical TESS LD departs
  from theory by ~0.2); Ivshina & Winn 2022 (ApJS 259, 62).

## 5. Astrophysical interpretation context

### 5.1 The Neptunian desert, ridge and savanna (active, unresolved)
* Classic boundaries: Szabó & Kiss 2011 (ApJL 727, L44); Mazeh et al. 2016 (A&A 589, A75);
  flux-defined edge: Lundkvist et al. 2016 (Nat. Commun. 7, 11201).
* Ridge: Castro-González et al. 2024 (A&A 689, A250) find a "Neptunian ridge" at 3.2 ≲ P ≲ 5.7 d in
  Kepler; Castro-González 2026 (arXiv:2611.03643; A&A DOI listed by Crossref, in press) finds the
  ridge at 5–8 R⊕ twice as dense as its surroundings in TESS (~3.1σ). Theory: high-eccentricity
  migration produces the ridge (Castro-González et al. 2026, A&A 709, L17); dynamical tides produce
  pile-up, ridge and desert (Zanazzi et al. 2026, ApJ 1010, 185).
* **Conflict:** Cui et al. 2026a (MNRAS 546, stag022; TESS FFI demographics, desert occurrence
  0.08 ± 0.01 per cent) and 2026b (MNRAS 553, stag2018): a distinct ridge is **not required** for
  6–8 R⊕; the desert extends to longer periods around hotter stars.
* Desert planets and follow-up: Doyle et al. 2025 (MNRAS 539, 3138; 64 TESS close-in Neptunes with
  HARPS, envelope fraction transition at T_eq ≈ 1300 K); LTT 9779 b (Jenkins et al. 2020, Nat.
  Astron. 4, 1148; X-ray: Fernández Fernández et al. 2024, MNRAS 527, 911); TOI-849 b (Armstrong et al.
  2020, Nature 583, 39). **Lockley et al. 2026** (arXiv:2612.13499; preprint): desert TOIs are highly
  susceptible to hierarchical-triple false positives that show *flat RVs*; multicolour photometry is
  needed.
* Relevance: desert occupancy is so low (~0.08 per cent) that a few false positives or mis-sized
  grazing planets change it materially; APCs in the desert are exactly such cases.

### 5.2 Giant planets at short period
* Hot-Jupiter occurrence from TESS: Zhou et al. 2019 (AJ 158, 141; 0.41 ± 0.10 per cent), Beleznay &
  Kunimoto 2022, Cui et al. 2026b (0.30/0.50/0.67 per cent for F/G/K). Uniform discovery sample: Yee
  et al. 2022 (AJ 164, 70; later papers' venues unverified).
* Radius ceiling: Thorngren & Fortney 2018 (AJ 155, 214; inflation efficiency vs irradiation);
  largest radius verified in this survey: HAT-P-70 b, 1.87 R_J (Zhou et al. 2019).
* Relevance: confirmed giant planets with P < 1 d are rare (only 11 CP/KP in the TOI table with
  P < 1 d and R_p > 8 R⊕), which makes the 54 APCs in that regime a sharp test case (doc 05).

## 6. Synthesis: what is established and what is open

**Established (not novel if re-done):** odd/even, occultation, centroid and duration tests; FPP from
population priors; RUWE as a binarity flag; transit+GP joint fitting; the grazing degeneracy and
its sampler-level remedy; the existence of the Neptunian desert.

**Open and testable with this project's data:**
1. **The planet fraction of the APC class** — asserted ("highly likely FP"), never measured;
   inconsistent downstream practice (§1).
2. **Calibrated performance of light-curve + Gaia diagnostics against *real* TFOP false positives**
   (not synthetic EBs) — recent preprints show synthetic-negative training is misleading.
3. **Graded Gaia binarity evidence** (sky-dependent RUWE, `ipd_frac_multi_peak`, NSS) used
   probabilistically in TESS vetting.
4. **Prior-driven versus data-driven grazing probabilities** across a sample.
5. **FP contamination of the desert/ridge** at the level needed to settle the Castro-González vs
   Cui disagreement — requires follow-up beyond photometry; the project can contribute only
   prioritisation.
