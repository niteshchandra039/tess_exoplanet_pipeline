"""
vetting/disposition.py — Provisional, rule-based disposition.

This is a transparent first pass that combines the vetting statistics; it is
*not* calibrated. It will be replaced by a classifier trained on TFOPWG
CP/KP versus FP/EB dispositions (see docs/review/03_next_version_plan.md).

Order of precedence (first match wins):

``UNDETERMINED``   sampler did not converge
``EB-LIKE``        odd/even > 3σ, or an occultation deeper than any planet
                   can produce (> 3σ), or a full transit implying R_p > 25 R⊕
``V-SHAPED``       Pr(grazing) > 0.5 (radius degenerate; EB or grazing planet)
``BLEND-POSSIBLE`` a Gaia neighbour could produce the signal with a ≤ 50 per cent eclipse
``PLANET-LIKE``    none of the above

Independent flags (do not change the class): ``host_binarity``,
``density_tension`` (|z_ρ| > 3), ``stellar_params_provisional``, ``k_at_prior_bound``
(> 5 per cent of the k posterior within 10 per cent of a prior edge: radius set by the prior).
"""

from __future__ import annotations

from typing import Any

RP_MAX_PLANET = 25.0
ODD_EVEN_SIGMA = 3.0
SECONDARY_SIGMA = 3.0
GRAZING_PROB = 0.5
Z_RHO = 3.0
K_BOUND_FRAC = 0.05


def classify(v: dict[str, Any], *, converged: bool | None) -> dict[str, Any]:
    flags: list[str] = []
    reasons: list[str] = []

    oe = v.get("odd_even_sigma")
    sec = v.get("secondary") or {}
    sec_depth, sec_err, sec_max = (sec.get("depth_ppm_phase05"), sec.get("depth_err_ppm"),
                                   v.get("max_planet_occultation_ppm"))
    p_graz = v.get("p_grazing")
    rp = v.get("rp_earth")
    z = v.get("z_rho")

    eb = []
    if oe is not None and oe > ODD_EVEN_SIGMA:
        eb.append(f"odd/even {oe:.1f}σ")
    if (sec_depth is not None and sec_err and sec_max is not None
            and sec_depth - SECONDARY_SIGMA * sec_err > sec_max):
        eb.append(f"secondary {sec_depth:.0f}±{sec_err:.0f} ppm > planetary max {sec_max:.0f} ppm")
    if rp is not None and (p_graz is not None and p_graz < GRAZING_PROB) and rp > RP_MAX_PLANET:
        eb.append(f"R_p={rp:.0f} R⊕ > {RP_MAX_PLANET:.0f} R⊕")

    if converged is False:
        cls = "UNDETERMINED"
        reasons.append("sampler not converged")
    elif eb:
        cls = "EB-LIKE"
        reasons += eb
    elif p_graz is not None and p_graz > GRAZING_PROB:
        cls = "V-SHAPED"
        reasons.append(f"Pr(grazing)={p_graz:.2f}")
    elif (v.get("blend") or {}).get("n_plausible_blends"):
        cls = "BLEND-POSSIBLE"
        reasons.append(f"{v['blend']['n_plausible_blends']} Gaia neighbour(s) could host a ≤50% eclipse")
    else:
        cls = "PLANET-LIKE"

    if (v.get("binarity") or {}).get("host_binarity"):
        flags.append("host_binarity")
    if z is not None and abs(z) > Z_RHO:
        flags.append("density_tension")
    if v.get("stellar_quality") not in ("isochrone", "catalog"):
        flags.append("stellar_params_provisional")
    if (v.get("frac_k_near_bound") or 0.0) > K_BOUND_FRAC:
        flags.append("k_at_prior_bound")
    return {"disposition": cls, "disposition_reasons": reasons, "flags": flags,
            "disposition_method": "rule-based v2 (provisional, uncalibrated)"}
