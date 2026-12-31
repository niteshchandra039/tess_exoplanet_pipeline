"""
vetting/shape.py — Posterior-based shape and stellar-density diagnostics.

* ``p_grazing`` = Pr(b > 1 − k): probability that the planet disc is not
  fully on the star at mid-transit. Above 0.5 the radius is degenerate with b.
* ``frac_k_near_bound``: posterior fraction within 10 per cent (in k) of either edge of the
  k prior support [K_MIN, K_MAX]. Above 5 per cent the radius is shaped by the prior
  (audit SCI-006) and the disposition carries the ``k_at_prior_bound`` flag.
* Full-transit-conditioned radius: R_p from the posterior samples with
  b < 1 − k (reported if ≥ 200 such samples).
* Stellar-density test z_ρ. The fit includes the catalogue density as a
  prior potential, so the posterior is pulled towards it. The *light-curve
  only* density is recovered by importance reweighting, i.e. dividing that
  potential out. If the reweighted effective sample size is too small (the
  prior dominates), the posterior value is reported and flagged; it is then
  a conservative (lower) bound on the tension.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np

MIN_FULL_SAMPLES = 200
MIN_REWEIGHT_ESS = 100


def _q(x: np.ndarray, w: np.ndarray | None = None, qs=(16, 50, 84)) -> list[float]:
    if w is None:
        return [float(v) for v in np.percentile(x, qs)]
    order = np.argsort(x)
    cw = np.cumsum(w[order]) / np.sum(w)
    return [float(np.interp(q / 100.0, cw, x[order])) for q in qs]


def grazing_stats(k: np.ndarray, b: np.ndarray, r_star_samples: np.ndarray | None = None) -> dict[str, Any]:
    from tess_pipeline.inference.transit_model import K_MAX, K_MIN

    graz = b > 1.0 - k
    out: dict[str, Any] = {"p_grazing": float(np.mean(graz)), "n_full_samples": int((~graz).sum()),
                           "frac_k_near_bound": float(np.mean((k > 0.9 * K_MAX) | (k < 1.1 * K_MIN)))}
    if r_star_samples is not None and (~graz).sum() >= MIN_FULL_SAMPLES:
        rp = k[~graz] * r_star_samples[~graz] * 109.20
        lo, med, hi = _q(rp)
        out.update(rp_earth_full=med, rp_earth_full_lo=med - lo, rp_earth_full_hi=hi - med)
    return out


def density_test(rho_post: np.ndarray, prior: tuple[float, float, float] | None) -> dict[str, Any]:
    """z_rho of the light-curve density against the catalogue/isochrone density."""
    if prior is None:
        lo, med, hi = _q(rho_post)
        return {"rho_lc": med, "rho_lc_lo": med - lo, "rho_lc_hi": hi - med, "z_rho": None,
                "rho_test": "no stellar density"}
    mu, em, ep = prior
    sig = np.where(rho_post < mu, em, ep)
    logw = 0.5 * ((rho_post - mu) / sig) ** 2 + np.log(sig)
    logw -= logw.max()
    w = np.exp(logw)
    ess = float(w.sum() ** 2 / np.sum(w**2))
    if ess >= MIN_REWEIGHT_ESS:
        lo, med, hi = _q(rho_post, w)
        mode = "likelihood-only (reweighted)"
    else:
        lo, med, hi = _q(rho_post)
        mode = "prior-dominated (posterior; lower bound on tension)"
    s_lc = 0.5 * (hi - lo)
    s_pr = ep if med > mu else em
    z = (med - mu) / math.hypot(s_lc, s_pr)
    return {"rho_lc": med, "rho_lc_lo": med - lo, "rho_lc_hi": hi - med, "rho_ratio": med / mu,
            "z_rho": float(z), "rho_reweight_ess": ess, "rho_test": mode}
