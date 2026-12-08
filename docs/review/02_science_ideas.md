# Improving the science: ideas and next projects

The pilot shows that the pipeline's real value is **not** another transit fitter. Its value is a **homogeneous, provenance-tracked re-analysis of a population that nobody else is analysing systematically**: the 481 TFOPWG *Ambiguous Planetary Candidates*. Every idea below builds on that position. They are ordered by scientific return per unit effort.

---

## A. Make the APC sample the paper (Paper I → Paper II)

**Science question.** What fraction of TESS APCs are planets, which ones, and *why* were they ambiguous?

**What to add.**
1. **Vetting statistics per candidate.** These are the tests a referee will ask for first.
   * Odd/even depth difference: fit separate k for odd and even transits within the same model. Report Δk/σ.
   * Secondary eclipse: fit an occultation at phase 0.5 (and free phase for eccentric orbits). Report depth and its 3σ upper limit. A secondary deeper than the most a planet could produce means an EB. Compute that maximum as the thermal plus reflected depth from k, a/R★ and T_eq, with geometric albedo ≤ 0.5.
   * Centroid offset: difference imaging from the SPOC target pixel files, in-transit minus out-of-transit. Report offset/σ in arcsec.
   * Nearby-source check: use Gaia DR3 neighbours within 2.5 TESS pixels to compute, for each neighbour, the eclipse depth it would need to mimic the signal. Any neighbour that would need a depth below 100 % is a possible BEB.
   * Host binarity: Gaia RUWE > 1.4, `non_single_star`, and a Gaia radial-velocity-error excess.
   * TRICERATOPS FPP/NFPP (Giacalone et al. 2021), run on the same light curve.
   * ρ★ consistency z_ρ (already implemented) and V-shape probability Pr(b > 1 − k).
2. **A disposition model.** Combine these features into four classes: planet-like, likely EB/BEB, likely blend on target, undetermined. Train and calibrate on the ~6 000 TOIs that TFOPWG has already dispositioned as CP/KP versus FP/EB (gradient-boosted trees or logistic regression; keep it interpretable). Apply to the APCs, and report calibrated probabilities with reliability diagrams.
3. **Headline result.** "N_rescued APCs are planet-like at > 90 % probability; M are EB/BEB; the rest are limited by SNR." Add a table of follow-up priorities.

This is a self-contained MNRAS paper and a natural PhD or Master's chapter.

---

## B. Individual systems worth a letter or short paper

| Target | Why interesting | Next step |
|---|---|---|
| **TOI-1179.01** (TIC 148914726) | R_p = 5.1 ± 0.4 R⊕, P = 1.26 d, K-dwarf host, T_eq ≈ 1570 K: **inside the hot-Neptune desert** (Mazeh et al. 2016). Expected RV semi-amplitude K ≈ 14 m s⁻¹ for 20 M⊕, which a HARPS-class spectrograph can measure at T = 10.1. | All-sector refit, odd/even and secondary checks, archival high-resolution imaging (ExoFOP), then an RV proposal. Desert planets with measured masses are rare and in demand. |
| **TOI-1085.01** (TIC 381979901) | Very precise transit (13 sectors). The transit density is about 3.6× lower than the catalogue value. Either the host is evolved (R★ ≈ 1.9 R☉ would give R_p ≈ 24 R⊕, i.e. not a planet), or the orbit is eccentric (e ≳ 0.4, transit near apastron), or it is a blend. | Isochrone fit with Gaia parallax. If the star is a dwarf, the photoeccentric constraint becomes a science result: a high-e hot Jupiter progenitor. |
| **TOI-121.01** (TIC 207081058) | Clean warm Jupiter, P = 14.8 d, T_eq ≈ 910 K, ρ★ consistent. Warm Jupiters are key to tell apart high-e migration from disc migration. | Photoeccentric e posterior (Dawson & Johnson 2012) with isochrone ρ★. Add to a warm-Jupiter eccentricity sample. |
| **TOI-1114.01, TOI-1012.01** | Planet-sized or grazing companions to hot A/F hosts (T_eff ≈ 8000–8900 K). | Check for gravity darkening (asymmetric transit) and secondary eclipse / phase curve, which is also a strong EB test. Doppler tomography is the decisive follow-up. |
| **TOI-1060.01** | Grazing but small (4.8 +5.7/−1.4 R⊕), P = 2.07 d: possibly another desert object. | Needs the grazing reparameterisation (v2) to say anything. |
| **TOI-1115.01** | Period differs from the TOI value by 9.4σ. | All-sector transit times. This is either a stale ephemeris or TTVs. |

---

## C. Population-level science using pipeline outputs

1. **Photoeccentric eccentricity distribution of APC giants.** Once ρ★ comes from isochrones rather than the TIC, the transit-derived ρ_circ/ρ★ for every class-P giant constrains (e, ω). A hierarchical Beta(α, β) eccentricity distribution (Kipping 2013 prior form) for "APC giants" against confirmed giants tests whether APCs are preferentially eccentric or blended.
2. **Ephemeris maintenance.** Fit individual mid-transit times across *all* sectors. This updates ephemerides (catalogue ones go stale, cf. Ivshina & Winn 2022), searches for TTVs, and for P < 1 d giants (TOI-1012.01 if planetary) gives orbital-decay limits.
3. **Grazing statistics as a contamination estimator.** The observed grazing fraction (8/16) against the geometric expectation 2k/(1+k) ≈ 10–20 % gives an *independent, model-light estimate of EB contamination in the APC class*. With the full sample this becomes a quantitative result.
4. **Stellar variability by-products.** The GP hyperparameters (σ_GP, ρ_GP) on un-flattened data give rotation and activity measures for every host. Gyrochronology ages for planet hosts are a cheap but useful side catalogue.
5. **Single transits and duo-transits.** Extend the period search beyond baseline/3, especially for the long-period APCs (TOI-1192.01 at 45.9 d and TOI-1220.01 at 70.4 d). TESS duotransits with gaps of years are a growing niche (period aliases resolved by CHEOPS or ground-based photometry).

---

## D. Methods contributions (publishable in their own right)

1. **Grazing-safe parameterisation.** Sample (δ, T₁₄, T₁₂/T₁₄) with an analytic Jacobian back to (k, b), and compare posterior calibration against the (k, b) parameterisation using simulation-based calibration. Short methods paper or appendix.
2. **Cost model for transit-window GP inference.** Quantify the speed-up and the bias, if any, from fitting windows of ±n·T₁₄ rather than full light curves, as a function of variability amplitude and timescale. Useful to every TESS analysis.
3. **Calibrated detection statistics for TLS on multi-sector data.** Bootstrap or injection-calibrated SDE→FAP as a function of baseline and gaps, plus a proper period grid (Ofir 2014). Our pilot shows the default practice is easy to get wrong.

---

## E. Data you are not yet using

| Data | Gain |
|---|---|
| All sectors, not just the longest contiguous run | 2–10× baseline and better ephemerides |
| 20-s cadence (binned) where available | better ingress/egress, so the grazing degeneracy weakens |
| FFI light curves (QLP, TESS-SPOC, TGLC) at 200/600/1800 s | more sectors for APCs without 2-min data. Needs `texp` supersampling in the model. |
| Target pixel files | centroids and difference imaging for vetting |
| Gaia DR3 (RUWE, NSS, neighbours, XP spectra) | binarity and blend tests; better T_eff, R★ |
| ExoFOP-TESS notes, SG1–SG4 follow-up flags | ground truth on *why* each APC is ambiguous |
| CHEOPS / ground-based archival photometry | resolves V-shapes with higher SNR |

---

## F. Suggested publication sequence

1. **Paper I (this draft, after v2 rerun of the pilot plus control sample):** method, calibration, pilot.
2. **Paper II:** full 481-APC catalogue with vetting dispositions and the "rescued planets" list.
3. **Letters:** TOI-1179.01 (desert planet, once vetted plus RV) and TOI-1085.01 (eccentric or evolved host).
4. **Methods note:** grazing-safe parameterisation with SBC.
