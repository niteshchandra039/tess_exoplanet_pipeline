"""
vetting/gaia_checks.py — Gaia DR3 host-binarity and blend diagnostics.

Host binarity (any of these → ``host_binarity`` flag)
    * RUWE > 1.4 (unresolved companion perturbing the astrometry),
    * ``non_single_star`` > 0 (Gaia DR3 non-single-star solution),
    * ``ipd_frac_multi_peak`` > 2 per cent (image windows with a resolved
      second peak, a close visual double).

Blends
    For every Gaia neighbour within ``blend_radius`` (default 2 TESS pixels),
    the eclipse depth it would need to produce the observed signal is

        δ_n = δ_obs · F_target / F_n

    in the TESS band (magnitudes from Gaia via the TIC v8 relation). A
    neighbour with δ_n ≤ 1 cannot be excluded as the true host from
    photometry alone. Requiring δ_n ≤ 1 is lenient on blends: real eclipses
    rarely exceed ~50 per cent, so a ``plausible`` subset with δ_n ≤ 0.5 is
    also reported.
"""

from __future__ import annotations

from typing import Any

from tess_pipeline.catalogs.gaia import TESS_PIXEL_ARCSEC

RUWE_LIMIT = 1.4
MULTIPEAK_LIMIT = 2.0


def host_binarity(gaia: dict[str, Any]) -> dict[str, Any]:
    ruwe = gaia.get("ruwe")
    nss = gaia.get("non_single_star")
    mp = gaia.get("ipd_frac_multi_peak")
    reasons = []
    if ruwe is not None and ruwe > RUWE_LIMIT:
        reasons.append(f"RUWE={ruwe:.2f}")
    if nss:
        reasons.append(f"non_single_star={int(nss)}")
    if mp is not None and mp > MULTIPEAK_LIMIT:
        reasons.append(f"ipd_frac_multi_peak={mp:.0f}%")
    return {"ruwe": ruwe, "non_single_star": nss, "ipd_frac_multi_peak": mp,
            "host_binarity": bool(reasons), "host_binarity_reasons": reasons}


def blend_check(
    gaia: dict[str, Any],
    depth_ppm: float | None,
    *,
    blend_radius_arcsec: float = 2.0 * TESS_PIXEL_ARCSEC,
) -> dict[str, Any]:
    t_target = gaia.get("tmag_gaia")
    neigh = gaia.get("neighbours") or []
    if depth_ppm is None or t_target is None:
        return {"n_neighbours": len(neigh), "n_viable_blends": None, "n_plausible_blends": None,
                "viable_blends": []}
    depth = depth_ppm * 1e-6
    viable = []
    n_in = 0
    for n in neigh:
        sep, t_n = n.get("sep_arcsec"), n.get("tmag_gaia")
        if sep is None or t_n is None or sep > blend_radius_arcsec:
            continue
        n_in += 1
        ratio = 10 ** (-0.4 * (t_n - t_target))        # F_n / F_target
        req = depth / ratio
        if req <= 1.0:
            viable.append({"source_id": n.get("source_id"), "sep_arcsec": sep,
                           "delta_tmag": t_n - t_target, "required_depth": req})
    viable.sort(key=lambda v: v["required_depth"])
    return {
        "n_neighbours": n_in,
        "n_viable_blends": len(viable),
        "n_plausible_blends": sum(v["required_depth"] <= 0.5 for v in viable),
        "viable_blends": viable[:10],
        "blend_radius_arcsec": blend_radius_arcsec,
    }
