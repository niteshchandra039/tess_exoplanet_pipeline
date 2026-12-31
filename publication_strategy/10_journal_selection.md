# 10 — Journal selection

*31 December 2026.*

**Source of the policy figures:** official pages loaded on 31 December 2026.
* academic.oup.com: the MNRAS General Instructions and open-access pages, and the RASTI
  instructions. The MNRAS Author_Charges page was blocked by a bot check.
* journals.aas.org: charges, scope, data and software pages.
* edpsciences.org: the A&A Subscribe to Open notice and the price list. All aanda.org pages were
  blocked by a CAPTCHA.
* iopscience.iop.org: the PASP pages.
* astro.theoj.org and joss.theoj.org.

**Re-check every charge immediately before submission.**

## 1. Candidate journals

| Journal | Scope fit | Open access and cost (as stated on official pages) | Comparable recent papers (verified) | Main editorial risk |
|---|---|---|---|---|
| **MNRAS** | Original research in astronomy; catalogues encouraged, with VizieR deposit. The paper whose APC assumption is tested (Beleznay & Kunimoto 2022) and the Triple-9 catalogues appeared here | Fully OA since Jan 2024, CC BY. APC **£2,356** per paper (labelled "2025/26"; RAS members −20 %). No page charges. Automatic waiver for eligible low- and middle-income countries; discretionary waivers; Read & Publish deals | Cacciapuoti et al. 2022; Magliano et al. 2023a,b; Beleznay & Kunimoto 2022 | Seen as "catalogue without astrophysics" if f_pl is not the headline |
| **AJ** | Exoplanets, methods, surveys, software | Fully OA since 2022. Charge by "quanta" (350 words or one figure/table = 1): **$1,425** (≤ 30), **$3,162** (31–50), **$5,581** (51–100), $250 surcharge above 100. No waivers listed | LEO-Vetter (Kunimoto et al. 2025); ExoMiner++ (Valizadegan et al. 2025); Sha et al. 2026; Tschudi 2026 (resubmitted to AJ) | Strong competition from well-resourced vetting teams; the cost rises with length |
| **ApJS** | Explicitly "catalogs and large compilations of data" | Same AAS charges as AJ | COUNTESS I (Hotnisky et al. 2026); Prša et al. 2022; Guerrero et al. 2021 | Needs a substantial catalogue; science framing is less central |
| **RASTI** | Methods: statistics, ML, pipelines, software | Fully OA, **£1,339** (undated; RAS −20 %); waivers as MNRAS | None found on TESS vetting | Fits only if the paper becomes methods-led |
| **A&A** | Broad astrophysics | Subscribe to Open confirmed for 2026; **2027 status not stated**. EDP price list shows €1,650 for 2026. Page charges for non-sponsoring countries **not verified** (search excerpts only: €150 per page within a 12+8-page cap). Whether India is a sponsoring country was not verified | Desert/ridge work (Castro-González et al. 2024, 2026) | Page cap for long catalogue papers; possible page charges |
| **PASP** | Data analysis, software, techniques | **Hybrid**. OA fee $2,780 / €1,950 / £1,700; otherwise $110 per page | Dallas et al. 2026 (ExoVetter) | Less natural for a population result |
| **Open J. Astrophys.** | Any astro-ph topic | Free (arXiv overlay). Submissions paused until 4 Jan 2027 | — | Lower visibility to the TESS community; no copy-editing |
| **JOSS** (companion) | Software only | Free; requires at least 6 months of public repository history | — | Not for results |

## 2. Recommendation

### Primary: MNRAS
* **Scientific alignment.** The result directly tests an assumption published in MNRAS (Beleznay &
  Kunimoto 2022), and the closest uniform re-vetting catalogues are MNRAS papers.
* **Format.** No length penalty; catalogue deposit at CDS is expected; single-anonymous review.
* **Cost.** £2,356 at the 2025/26 rate. Before submission, check:
  * whether the corresponding author's institution has a Read & Publish agreement with OUP;
  * whether India is on OUP's automatic-waiver country list. **Not verified here.** If it is not,
    a discretionary waiver can be requested before acceptance.

### Alternative 1: AJ
* The most natural home for TESS vetting methodology. The likely referees for LEO-Vetter- and
  ExoMiner-type work publish there.
* **Cost depends on length.** A 40–50-quanta paper costs $3,162, and AAS lists no waivers.
* **Choose AJ over MNRAS if** the institution covers AAS charges, or if the paper becomes
  methods-and-calibration-led.

### Alternative 2: RASTI
* **Choose RASTI if** the population result is inconclusive (H_A3 null) and the contribution is
  mainly the calibrated vetting framework and its information limits.
* It is also the cheapest of the fully open-access options with full copy-editing.

### Companion software paper
JOSS, once the repository has been public for 6 months.

## 3. Pre-submission checklist for the target journal
* **Data availability statement:** required by MNRAS and RASTI.
* **Machine-readable catalogue:** for CDS (MNRAS) or the AAS MRT format.
* **Code:** archived with a DOI (Zenodo).
* **Generative-AI use declaration:** required at OJAp. Check MNRAS's current policy.
* **Charges:** re-verify all of them.
