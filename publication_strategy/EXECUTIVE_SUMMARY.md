# Executive summary — publication strategy for the TESS APC project

*31 December 2026. This summarises the documents 01–12 in this folder; read those for evidence.
Labels: [Established] verified; [Preliminary] one test or target; [Hypothesis] untested.*

**Where things stand.** The audited pipeline is sound in its arithmetic. It has not been validated
end-to-end and has produced **no posterior on real data**. The v1 pilot is unreliable.

**What to do.** Do not publish the current paper. Redirect it to *measuring* the planet fraction of
the APC class, calibrated on TOIs whose nature is known. That question is open, citable and
answerable with data that already exist.

---

### 1. Are the existing results scientifically reliable?
**No.** [Established]

**The v1 pilot is unreliable:**
* four of the 19 manuscript targets rest on invented stellar inputs;
* one chain never moved;
* five fits have divergences;
* the grazing fraction is shaped by a truncated prior.

**The v2 pipeline has never completed a fit on real data.**
* Its only attempt (9 Dec 2026) exposed a new defect: a TLS duration error made the same transit
  count as two planets.
* That defect is fixed locally.
* The rerun was cut off mid-sampling when the session ended.

**What is reliable:**
* the derived-parameter arithmetic, verified to within 0.7 per cent;
* the audited model design.

### 2. Are they sufficiently novel to justify publication?
**Not as framed.** A catalogue of rule-based labels would duplicate the established practice of
uniform TOI vetting (Triple-9, LEO-Vetter, ExoMiner++, TRICERATOPS), and the labels are
uncalibrated.

**The sample itself is new as a modelled class.**
* No quantitative study of APCs has been published.
* The only APC-specific work is a qualitative visual-vetting preprint (Khan et al. 2026,
  arXiv:2607.08132).
* Novelty must therefore come from a calibrated measurement, not from the pipeline.

### 3. Most significant unresolved question
**What is the planet fraction of the TFOPWG APC class, and on what does it depend?**

**The label has never been measured, yet it is used in four inconsistent ways:**
* assumed false positives in occurrence studies (Beleznay & Kunimoto 2022, whose working definition
  is "highly likely but not confirmed false positive");
* excluded from demographic samples (Sha et al. 2026);
* dropped from ML training (ExoMiner++);
* kept in mission target lists (PLATO LOPS2).

**APCs sit where contamination matters most.** [Established, descriptive] 11 per cent of APCs are
giant-sized signals at P < 1 d, against about 1 per cent of confirmed or known planets and 4 per
cent of false positives. They are also over-represented around hot and large stars.

### 4. Original contribution this project could realistically make
* **A measured planet fraction** of the APC class, overall and by regime.
* **A calibrated P(planet) for every analysable APC.** Calibration uses about 300 confirmed or known
  planets and about 300 false positives, run through the identical pipeline and matched to the APC
  distribution.
* **A quantified limit on what TESS photometry plus Gaia DR3 can decide,** as a function of S/N.
* **A definitive answer for the 54 ultra-short-period giant APCs.**

A null result, meaning the diagnostics cannot discriminate, would itself be a meaningful
contribution.

### 5. Additional research needed
**Engineering:**
* Commit and synchronise the fixes. The cluster copy still has the duplicate-signal defect.
* Install the package and pin the environment.
* Fix the open audit items (SCI-004, -007, -008, -010, -012, -013, -016).

**New diagnostics:**
* graded Gaia binarity (sky-dependent RUWE, IPD, NSS);
* SPOC DV centroid offsets;
* eccentricity-marginalised density;
* odd/even at 2P with red-noise inflation.

**Analysis and validation:**
* Build the matched labelled samples.
* Run a timing pilot.
* Calibration runs, then a calibrated classifier with label noise, then the APC mixture model.
* Validate by mixture-recovery tests, full-pipeline injection–recovery, alternative
  parameterisations, and object-by-object comparison with TRICERATOPS, ExoMiner++, Triple-9 and
  the Prša EBs.

**Estimate:** about 6–8 months part-time, and 10–25 k core-hours (to be confirmed by the pilot).

### 6. Strongest achievable publication outcome
* **Best case:** one solid main-journal paper presenting the APC class's measured planet fraction
  with a calibrated catalogue. This assumes calibration and validation succeed.
* **Follow-on:** a second paper on false-positive contamination of the Neptunian desert and ridge,
  which is an active, conflicting debate. Decisive answers there need follow-up beyond
  photometry.
* **If the diagnostics prove uninformative:** a methods paper on calibrated vetting and its
  information limits.

### 7. Target journal and why
**Primary: MNRAS.**
* It is where the APC = FP assumption and the closest uniform re-vetting catalogues were published.
* No length penalty; catalogues are deposited at CDS.
* Fully open access; APC £2,356 at the 2025/26 rate.
* Check before submission: whether India qualifies for OUP's automatic waiver (not verified), and
  any Read & Publish agreement.

**Alternatives:**
* **AJ:** the natural home for TESS vetting methods; $1,425–5,581 depending on length, with no
  waivers listed.
* **RASTI:** if the result is methods-led; £1,339.

**Avoid A&A** unless its 2027 Subscribe to Open status and page charges are confirmed. Its page
charges could not be verified, and Subscribe to Open for 2027 is unconfirmed.

### 8. Immediate next steps
Each needs your approval.
1. Commit the 17 uncommitted local files and synchronise the cluster copy.
2. `pip install -e .`, pin the environment, and add provenance to outputs.
3. Count 2-min availability for the APC, CP, KP and FP classes. This is a MAST metadata query only.
4. Benchmark run on 3 known hot Jupiters and 3 known EBs, in science mode on the cluster. This is
   decision point D1.
5. Timing pilot on 10 targets (decision point D2).
6. Fix the `gilbert2022` reference in the manuscript.
7. Add ADS bibcodes to `references.bib`.

### 9. Worth pursuing as is, or redirect?
**Redirect.**
* **Keep:** the pipeline, the audit work, and the v1 post-mortem as an appendix.
* **Replace the scientific aim:** from "re-characterise and label every APC" to "measure what the
  APC label means, with calibrated uncertainties".
* **Abandon conditions** (doc 11):
  * a benchmark failure that cannot be fixed;
  * compute infeasible even at reduced scale (fall back to the USP-giant study);
  * uninformative diagnostics (fall back to a methods paper);
  * being scooped (re-position as an independent comparison).

---

## Limitations of this assessment
* **Literature checks:** arXiv, Crossref and official pages only. No ADS bibcodes were verified.
  Grey literature is under-sampled. Most papers were read at abstract level only; full text was read
  only for Beleznay & Kunimoto 2022 and partly for a few others.
* **Repository inspection:** v2 behaviour on real data is known from one aborted run only.
* **Compute estimates:** extrapolated from one target's partial timing.
* **Journal charges:** two official pages could not be loaded (MNRAS charges, aanda.org). Some A&A
  figures are unverified.
* **File locations:**
  * The complete set is in the local repository's `publication_strategy/`.
  * The SFTP mount to the cluster dropped during the work. Earlier drafts of 01 and 02 are on the
    cluster copy; the local versions supersede them.
  * The folder has to be synchronised to the cluster.
* **No project files were modified.**
