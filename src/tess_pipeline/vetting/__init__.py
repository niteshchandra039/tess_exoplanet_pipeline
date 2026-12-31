"""
vetting — False-positive diagnostics for TESS candidates.

:func:`run_vetting` combines, for every fitted signal,

* light-curve tests (odd/even depth, secondary eclipse) — ``lightcurve_tests``
* posterior shape tests (grazing probability, light-curve stellar density) — ``shape``
* Gaia DR3 host-binarity and blend tests — ``gaia_checks``

into a provisional disposition (``disposition``).
"""

from __future__ import annotations

from typing import Any

import numpy as np

from tess_pipeline.utils.logging import get_logger
from tess_pipeline.vetting import gaia_checks, lightcurve_tests, shape
from tess_pipeline.vetting.disposition import classify

log = get_logger(__name__)


def _posterior_samples(posterior: Any, name: str, i: int, npl: int) -> np.ndarray | None:
    post = posterior["posterior"] if not hasattr(posterior, "posterior") else posterior.posterior
    if name not in post:
        return None
    a = np.asarray(post[name].values)
    if a.ndim == 3:
        return a[..., i].ravel()
    return a.ravel()


def _split_normal(mu: float, em: float, ep: float, n: int, rng: np.random.Generator) -> np.ndarray:
    z = rng.standard_normal(n)
    return np.where(z < 0, mu + z * em, mu + z * ep)


def run_vetting(results: Any) -> dict[str, Any]:
    """Compute vetting statistics and provisional dispositions; stores ``results.vetting``."""
    from tess_pipeline.inference.transit_model import _density_prior

    model = results.model or {}
    stellar = results.stellar or {}
    gaia = getattr(results, "gaia", {}) or {}
    dets = results.metadata.get("detections", []) or []
    planets = results.planets or []
    npl = len(planets)
    converged = (results.diagnostics or {}).get("converged")
    rng = np.random.default_rng(1)
    prior = _density_prior(stellar)

    binarity = gaia_checks.host_binarity(gaia)
    out: dict[str, Any] = {"binarity": binarity, "gaia_source_id": gaia.get("source_id"),
                           "stellar_quality": stellar.get("stellar_quality"), "planets": []}
    ephems = [{"period": p["period"], "epoch": p["t0"], "duration_hr": p.get("t14_hr")} for p in planets]
    # unfitted catalogue signals (FP/FA): masked to ±T14 like the fit windows (the occultation
    # test masks ±0.75 x the given duration, hence 4/3)
    excluded = [{"period": e["period"], "epoch": e["epoch"], "duration_hr": 4.0 / 3.0 * (e.get("duration_hr") or 3.0)}
                for e in (results.metadata.get("excluded_catalogue_signals") or []) if e.get("epoch") is not None]

    for i, pl in enumerate(planets):
        v: dict[str, Any] = {"planet": i + 1, "stellar_quality": stellar.get("stellar_quality")}
        P, t0, t14 = pl["period"], pl["t0"], (pl.get("t14_hr") or 3.0) / 24.0
        if i < len(dets):
            v["toi"] = dets[i].get("catalogue_toi")
            v["tfopwg_disp"] = dets[i].get("catalogue_tfopwg_disp")

        # posterior shape
        k = _posterior_samples(results.posterior, "rp_r_star", i, npl)
        b = _posterior_samples(results.posterior, "b", i, npl)
        rho = _posterior_samples(results.posterior, "rho_star", i, npl)
        if k is not None and b is not None:
            r_s = None
            if stellar.get("r_star") and stellar.get("r_star_err"):
                r_s = _split_normal(stellar["r_star"], stellar.get("r_star_em") or stellar["r_star_err"],
                                    stellar.get("r_star_ep") or stellar["r_star_err"], len(k), rng)
            v.update(shape.grazing_stats(k, b, r_s))
        if rho is not None:
            v.update(shape.density_test(rho, prior))
        v["rp_earth"] = pl.get("rp_earth")

        # depth from the posterior model curve (falls back to the search depth)
        depth = model.get(f"depth_model_ppm_p{i}")
        if depth is None and i < len(dets) and dets[i].get("depth"):
            depth = 1e6 * dets[i]["depth"]
        v["depth_ppm"] = depth

        # odd / even on detrended windowed data with other planets removed
        if model.get("detrended_flux") is not None and model.get(f"light_curve_p{i}") is not None:
            det_flux = np.asarray(model["detrended_flux"], float).copy()
            for j in range(npl):
                if j != i and model.get(f"light_curve_p{j}") is not None:
                    det_flux -= np.asarray(model[f"light_curve_p{j}"]) - 1.0
            oe = lightcurve_tests.odd_even_test(
                np.asarray(model["time"]), det_flux, np.asarray(model["flux_err"]),
                np.asarray(model[f"light_curve_p{i}"]), period=P, epoch=t0, t14=t14)
            v["odd_even"] = oe
            v["odd_even_sigma"] = oe.get("odd_even_sigma")

        # secondary eclipse: local baseline + box per event on the UN-flattened stitched
        # curve (SG flattening absorbs most of an eclipse, audit SCI-001). The flattened
        # curve is used only if the raw one is unavailable, and the result is then marked.
        lc_raw = getattr(results, "lightcurve_raw", None)
        lc = lc_raw if lc_raw is not None else results.lightcurve
        if lc is not None:
            v["secondary"] = lightcurve_tests.secondary_eclipse_test(
                lc.time.value, lc.flux.value, lc.flux_err.value if lc.flux_err is not None else None,
                period=P, epoch=t0, t14=t14,
                mask_ephemerides=[e for j, e in enumerate(ephems) if j != i] + excluded)
            v["secondary"]["input"] = "pdcsap_unflattened" if lc_raw is not None else "flattened"
            if lc_raw is None:
                log.warning("Secondary-eclipse test on the flattened light curve: depth may be underestimated")
        v["max_planet_occultation_ppm"] = lightcurve_tests.max_planet_occultation_ppm(
            pl.get("rp_r_star"), pl.get("a_r_star"), stellar.get("teff"))

        v["blend"] = gaia_checks.blend_check(gaia, depth)
        v["binarity"] = binarity
        v.update(classify(v, converged=converged))
        out["planets"].append(v)
        log.info("Vetting planet %d: %s %s %s", i + 1, v["disposition"], v["disposition_reasons"], v["flags"])

    results.vetting = out
    return out
