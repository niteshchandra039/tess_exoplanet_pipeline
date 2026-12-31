"""
inference/transit_model.py — v2 transit + GP model (PyMC + exoplanet + celerite2).

Data
----
Un-flattened PDCSAP flux in windows around every transit (``data/windows.py``),
in parts per thousand (ppt) relative to each sector's out-of-transit median.

Model
-----
    y = 10³ Σ_p λ_p(t) + μ_s + GP(t) + ε,   ε ~ N(0, σ_i² + s_s²)

* λ_p: quadratically limb-darkened transit of planet p (Agol et al. 2020),
  supersampled for exposures longer than 200 s.
* μ_s, s_s: per-sector offset and jitter.
* GP: SHO kernel (Q = 1/√2), σ_GP and ρ_GP free. ρ_GP is bounded below by
  1.5 × the longest T14 so the GP cannot absorb the transit itself.
* Planet parameters: P, t0 (re-referenced to the middle of the data),
  ln k ~ U(ln K_MIN, ln K_MAX) = U(ln 0.005, ln 1), b = b_frac (1 + k) with b_frac ~ U(0, 1),
  Kipping (2013) q1, q2.
* One planet: T14 is sampled (log-uniform) and ρ★ follows from the
  duration, P, k and b; the stellar density enters as a (split-)normal
  potential. Two or more planets: a single shared ln ρ★ is sampled
  (v1 averaged per-planet densities, which left T14 unconstrained).
* Optional eccentricity: (√e cos ω, √e sin ω) on the unit disk with the
  Kipping (2013b) Beta(0.867, 3.03) prior.

Sampling
--------
Staged MAP optimisation from the TLS/TOI ephemeris, then NUTS. Per-cadence
model curves are *not* stored for every draw (the v1 out-of-memory failure):
they are recomputed for ``ppc_draws`` thinned draws after sampling.
"""

from __future__ import annotations

import math
import os
from typing import Any

import numpy as np

from tess_pipeline.data.windows import FitData
from tess_pipeline.utils.cpus import available_cpus
from tess_pipeline.utils.logging import get_logger
from tess_pipeline.utils.timeconv import shift_epoch_near

log = get_logger(__name__)

G_CGS = 6.674e-8
RHO_CONST = 3.0 * math.pi / (G_CGS * 86400.0**2)  # rho [g cm^-3] = RHO_CONST (a/R)^3 / P[d]^2
RHO_SUN = 1.40984
# Radius-ratio prior support (log-uniform). The upper bound was 0.5 in v1/v2.0, which truncated
# grazing and EB-like posteriors (audit SCI-006); k = 1 admits any eclipse up to a companion as
# large as the star. exoplanet's light curve matches batman to 0.01 ppm up to k = 1
# (audit/scripts/07_sci006_large_k_lightcurve.py).
K_MIN, K_MAX = 0.005, 1.0
PHASE_GRID_HALF_T14 = 1.5     # model curves span ±1.5 T14 around mid-transit
N_PHASE = 300

TRACE_EXCLUDE = ("light_curves", "gp_pred")


def _planet_inits(planets: list[dict[str, Any]], t_mid: float) -> dict[str, np.ndarray]:
    P = np.array([float(p["period"]) for p in planets])
    t0 = np.array([shift_epoch_near(float(p["epoch"]), float(p["period"]), t_mid) for p in planets])
    t14 = np.array([(p.get("duration_hr") or 3.0) / 24.0 for p in planets])
    depth = np.array([p.get("depth") or 1e-3 for p in planets], dtype=float)
    depth = np.clip(np.nan_to_num(depth, nan=1e-3), 1e-5, 0.9)
    ror = np.clip(np.sqrt(depth), 0.01, 0.95 * K_MAX)
    return {"period": P, "t0": t0, "t14": t14, "ror": ror}


def _density_prior(stellar: dict[str, Any] | None) -> tuple[float, float, float] | None:
    """(rho, sigma_minus, sigma_plus) in g cm^-3, or None."""
    if not stellar:
        return None
    rho = stellar.get("rho_star")
    if rho is None or not rho > 0:
        return None
    em = stellar.get("rho_star_em") or stellar.get("rho_star_err")
    ep = stellar.get("rho_star_ep") or stellar.get("rho_star_err")
    if not em or not ep:
        return None
    return float(rho), abs(float(em)), abs(float(ep))


def build_model(
    data: FitData,
    planets: list[dict[str, Any]],
    stellar: dict[str, Any] | None,
    *,
    eccentric: bool = False,
    density_prior: bool = True,
    gp_kernel: str = "SHO",
    gp_prior: str = "window",
    window_half: float | None = None,
    init_dispersion: float = 2.0,
) -> tuple[Any, dict[str, Any]]:
    """Construct the PyMC model. Returns (model, info)."""
    import celerite2.pymc as c2
    import exoplanet as xo
    import pymc as pm
    import pytensor.tensor as pt

    npl = len(planets)
    t = data.time
    y = (data.flux - 1.0) * 1e3
    yerr = data.flux_err * 1e3
    sidx = data.sector_index
    ns = data.n_sectors
    t_mid = 0.5 * (t.min() + t.max())
    init = _planet_inits(planets, t_mid)
    baseline = t.max() - t.min()
    n_orb = np.maximum(baseline / init["period"], 1.0)
    t14max = float(init["t14"].max())
    rho_prior = _density_prior(stellar) if density_prior else None
    # Record of every prior as actually set for this target (written to *_metadata.json).
    priors: dict[str, Any] = {
        "mean_flux_ppt": "Normal(0, 10) per sector",
        "log_jitter": "Normal(ln(0.1 median σ), 2) per sector",
        "period": {"dist": "Normal", "mu": init["period"].tolist(),
                   "sigma": (0.25 * init["t14"] / n_orb).tolist()},
        "t0": {"dist": "Normal", "mu": init["t0"].tolist(), "sigma": (0.25 * init["t14"]).tolist()},
        "log_ror": {"dist": "Uniform", "lower": math.log(K_MIN), "upper": math.log(K_MAX),
                    "k_min": K_MIN, "k_max": K_MAX},
        "b": "b_frac (1 + k), b_frac ~ Uniform(0, 1)",
        "limb_darkening": "Kipping (2013) q1, q2 ~ Uniform(0, 1)",
        "eccentricity": "Kipping (2013b) Beta(0.867, 3.03), e < 0.95" if eccentric else "fixed 0",
        "stellar_density": ({"dist": "split-normal", "mu": rho_prior[0], "sigma_minus": rho_prior[1],
                             "sigma_plus": rho_prior[2]} if rho_prior is not None
                            else "LogNormal(ln ρ☉, 2) (no stellar density available)" if npl == 1
                            else "Normal(ln ρ☉, 3) on ln ρ★, no stellar density available"),
    }

    with pm.Model() as model:
        # ── per-sector systematics ─────────────────────────────────────────
        mean_flux = pm.Normal("mean_flux", mu=0.0, sigma=10.0, shape=ns)
        med_err = np.array([np.median(yerr[sidx == k]) for k in range(ns)])
        log_jitter = pm.Normal("log_jitter", mu=np.log(0.1 * med_err), sigma=2.0, shape=ns)

        # ── ephemeris ──────────────────────────────────────────────────────
        period = pm.Normal("period", mu=init["period"], sigma=0.25 * init["t14"] / n_orb, shape=npl)
        t0 = pm.Normal("t0", mu=init["t0"], sigma=0.25 * init["t14"], shape=npl)

        # ── shape ──────────────────────────────────────────────────────────
        log_ror = pm.Uniform("log_ror", lower=np.log(K_MIN), upper=np.log(K_MAX), shape=npl,
                             initval=np.log(init["ror"]))
        ror = pm.Deterministic("rp_r_star", pt.exp(log_ror))
        b_frac = pm.Uniform("b_frac", lower=0.0, upper=1.0, shape=npl, initval=np.full(npl, 0.4))
        b = pm.Deterministic("b", b_frac * (1.0 + ror))
        q1 = pm.Uniform("q1", 0.0, 1.0, initval=0.36)
        q2 = pm.Uniform("q2", 0.0, 1.0, initval=0.3)
        u1 = pm.Deterministic("u1", 2.0 * pt.sqrt(q1) * q2)
        u2 = pm.Deterministic("u2", pt.sqrt(q1) * (1.0 - 2.0 * q2))

        ecc = omega = None
        g = 1.0
        if eccentric:
            ecs = pm.Uniform("ecs", lower=-1.0, upper=1.0, shape=(2, npl), initval=np.full((2, npl), 0.01))
            ecc = pm.Deterministic("ecc", pt.sum(ecs**2, axis=0))
            omega = pm.Deterministic("omega", pt.arctan2(ecs[1], ecs[0]))
            pm.Potential("ecc_unit_disk", pt.switch(pt.all(ecc < 0.95), 0.0, -np.inf))
            pm.Potential("ecc_prior", pt.sum(pm.logp(pm.Beta.dist(0.867, 3.03), pt.clip(ecc, 1e-6, 0.95))))
            g = (1.0 + ecc * pt.sin(omega)) / pt.sqrt(1.0 - ecc**2)

        # ── stellar density ────────────────────────────────────────────────
        if npl == 1:
            lo = max(0.005, 0.25 * init["t14"][0])
            hi = min(0.45 * init["period"][0], 4.0 * init["t14"][0])
            priors["log_t14"] = {"dist": "Uniform", "lower": math.log(lo), "upper": math.log(hi)}
            log_t14 = pm.Uniform("log_t14", lower=np.log(lo), upper=np.log(hi), shape=1,
                                 initval=np.log(np.clip(init["t14"], 1.01 * lo, 0.99 * hi)))
            t14 = pm.Deterministic("t14", pt.exp(log_t14))
            sin_arg = pt.sin(np.pi * t14 * g / period)
            a_rs = pt.sqrt(b**2 + ((1.0 + ror) ** 2 - b**2) / sin_arg**2)
            rho_vec = pm.Deterministic("rho_star", RHO_CONST * a_rs**3 / period**2)
            rho_star = rho_vec[0]
            if rho_prior is not None:
                mu, em, ep = rho_prior
                sig = pt.switch(rho_star < mu, em, ep)
                pm.Potential("stellar_density_prior",
                             -0.5 * ((rho_star - mu) / sig) ** 2 - pt.log(sig))
            else:  # weak, documented prior when no stellar density is available
                pm.Potential("stellar_density_prior",
                             pm.logp(pm.LogNormal.dist(mu=np.log(RHO_SUN), sigma=2.0), rho_star))
        else:
            mu = rho_prior[0] if rho_prior else RHO_SUN
            log_rho = pm.Normal("log_rho_star", mu=np.log(mu), sigma=3.0, initval=np.log(mu))
            rho_star = pm.Deterministic("rho_star", pt.exp(log_rho))
            if rho_prior is not None:
                _, em, ep = rho_prior
                sig = pt.switch(rho_star < mu, em, ep)
                pm.Potential("stellar_density_prior",
                             -0.5 * ((rho_star - mu) / sig) ** 2 - pt.log(sig))

        orbit_kw = dict(period=period, t0=t0, b=b, rho_star=rho_star, ror=ror)
        if eccentric:
            orbit_kw.update(ecc=ecc, omega=omega)
        orbit = xo.orbits.KeplerianOrbit(**orbit_kw)
        star = xo.LimbDarkLightCurve(u1, u2)

        # ── light curve, segment by segment for exposure-time supersampling ──
        texp_pt = np.array([data.texp[k] for k in sidx])
        segs = _segments(texp_pt)
        pieces = []
        for a, z in segs:
            te = float(texp_pt[a])
            kw = {"texp": te, "oversample": 7} if te * 86400.0 > 200.0 else {}
            pieces.append(star.get_light_curve(orbit=orbit, r=ror, t=t[a:z], **kw))
        lcs = pt.concatenate(pieces, axis=0) if len(pieces) > 1 else pieces[0]
        light_curves = pm.Deterministic("light_curves", 1e3 * lcs)
        mean_model = pt.sum(light_curves, axis=-1) + mean_flux[sidx]

        # ── GP ─────────────────────────────────────────────────────────────
        y_std = float(np.std(y))
        log_sigma_gp = pm.Normal("log_sigma_gp", mu=np.log(max(0.5 * y_std, 1e-3)), sigma=2.0)
        rho_gp_lo = max(1.5 * t14max, 0.05)
        if gp_prior == "window":
            # Within a window of half-width w the data constrain GP time-scales up to
            # a few w only; longer time-scales are degenerate with σ_GP (only the
            # curvature σ²/ρ² is measured). Bound ρ_GP accordingly.
            w = max(window_half or 0.0, 3.0 * t14max, 0.3)
            hi = max(5.0 * w, 2.0 * rho_gp_lo)
            priors["log_rho_gp"] = {"dist": "TruncatedNormal", "mu": math.log(max(1.5 * w, 1.2 * rho_gp_lo)),
                                    "sigma": 0.7, "lower": math.log(rho_gp_lo), "upper": math.log(hi)}
            log_rho_gp = pm.TruncatedNormal("log_rho_gp", mu=np.log(max(1.5 * w, 1.2 * rho_gp_lo)),
                                            sigma=0.7, lower=np.log(rho_gp_lo), upper=np.log(hi))
        else:  # "loose"
            priors["log_rho_gp"] = {"dist": "TruncatedNormal", "mu": math.log(max(3.0 * rho_gp_lo, 1.0)),
                                    "sigma": 1.5, "lower": math.log(rho_gp_lo), "upper": math.log(50.0)}
            log_rho_gp = pm.TruncatedNormal("log_rho_gp", mu=np.log(max(3.0 * rho_gp_lo, 1.0)), sigma=1.5,
                                            lower=np.log(rho_gp_lo), upper=np.log(50.0))
        priors["log_sigma_gp"] = {"dist": "Normal", "mu": math.log(max(0.5 * y_std, 1e-3)), "sigma": 2.0}
        priors["gp_kernel"] = "Matern32" if gp_kernel == "Matern32" else "SHO, Q = 1/sqrt(2)"
        sigma_gp = pm.Deterministic("sigma_gp", pt.exp(log_sigma_gp))
        rho_gp = pm.Deterministic("rho_gp", pt.exp(log_rho_gp))
        if gp_kernel == "Matern32":
            term = c2.terms.Matern32Term(sigma=sigma_gp, rho=rho_gp)
        else:
            term = c2.terms.SHOTerm(sigma=sigma_gp, rho=rho_gp, Q=1.0 / np.sqrt(2.0))
        gp = c2.GaussianProcess(term, mean=mean_model)
        gp.compute(t, diag=yerr**2 + pt.exp(2.0 * log_jitter)[sidx], quiet=True)
        gp.marginal("obs", observed=y)
        pm.Deterministic("gp_pred", gp.predict(y, include_mean=False))

        # ── model curves on a time-from-mid-transit grid (per planet) ─────────
        for i in range(npl):
            grid = np.linspace(-PHASE_GRID_HALF_T14, PHASE_GRID_HALF_T14, N_PHASE) * max(init["t14"][i], 0.02)
            single = xo.orbits.KeplerianOrbit(
                period=period[i], t0=t0[i], b=b[i], rho_star=rho_star, ror=ror[i],
                **({"ecc": ecc[i], "omega": omega[i]} if eccentric else {}))
            curve = star.get_light_curve(orbit=single, r=ror[i], t=t0[i] + grid)
            pm.Deterministic(f"lc_pred_p{i}", 1e3 * curve[:, 0])

    info = {"init": init, "t_mid": t_mid, "rho_prior": rho_prior, "npl": npl,
            "y": y, "yerr": yerr, "phase_half_t14": PHASE_GRID_HALF_T14, "priors": priors}
    return model, info


def _segments(texp: np.ndarray) -> list[tuple[int, int]]:
    """Contiguous index ranges with constant exposure time."""
    edges = np.flatnonzero(np.diff(texp) != 0) + 1
    starts = np.concatenate([[0], edges])
    ends = np.concatenate([edges, [len(texp)]])
    return list(zip(starts.tolist(), ends.tolist()))


def find_map(model: Any, info: dict[str, Any]) -> dict[str, Any]:
    """Staged MAP: noise → ephemeris/shape → everything."""
    import pymc as pm

    with model:
        start = model.initial_point()
        try:
            groups = [
                ["mean_flux", "log_jitter", "log_sigma_gp", "log_rho_gp"],
                ["t0", "log_ror", "b_frac"] + (["log_t14"] if "log_t14" in model.named_vars else ["log_rho_star"]),
                None,
            ]
            point = start
            for grp in groups:
                vars_ = None if grp is None else [model[v] for v in grp if v in model.named_vars]
                point = pm.find_MAP(start=point, vars=vars_, progressbar=False, maxeval=3000)
            return point
        except Exception as exc:  # noqa: BLE001
            log.warning("MAP optimisation failed (%s); starting from the prior initial point", exc)
            return start


def dispersed_inits(
    model: Any,
    map_point: dict[str, Any],
    chains: int,
    *,
    random_seed: int | None = 42,
    scale: float = 2.0,
    max_step: float = 1.0,
    max_tries: int = 20,
) -> list[dict[str, np.ndarray]]:
    """Over-dispersed chain starts around the MAP (audit SCI-005).

    Chain 0 starts at the MAP. Chain c > 0 starts at MAP + N(0, step^2) in the unconstrained
    space, with step_i = min(scale * sigma_i, max_step) and sigma_i = 1/sqrt(H_ii) the
    conditional width from the diagonal of the negative log-posterior Hessian at the MAP,
    estimated by central differences of the gradient (2 x 3 gradient calls per parameter).
    Scaling by the local width matters: PyMC's ``jitter+`` adds U(-1, 1) to every unconstrained
    value, which is days for the untransformed period and t0. Conditional widths underestimate
    marginal widths of correlated parameters (P-t0, k-b), so ``scale`` > 1 over-disperses. A
    draw with non-finite log-probability is redrawn; after ``max_tries`` the chain starts at the
    MAP. If the curvature cannot be computed, every chain starts at the MAP (old behaviour) and a
    warning is logged. A parameter with non-positive curvature is not perturbed. Returns one dict of constrained free-RV values per chain, for ``pm.sample(initvals=...)``.
    """
    rng = np.random.default_rng(random_seed)
    value_vars = model.value_vars
    names = [v.name for v in value_vars]
    x0 = {n: np.asarray(map_point[n], dtype=float) for n in names}
    rv_names = [rv.name for rv in model.free_RVs]
    outs = model.unobserved_value_vars
    to_constrained = model.compile_fn(outs, inputs=value_vars, on_unused_input="ignore", point_fn=True)
    out_names = [o.name for o in outs]

    def constrained(point: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
        vals = dict(zip(out_names, to_constrained(point)))
        return {n: np.asarray(vals[n]) for n in rv_names}

    inits = [constrained(x0)]
    if chains <= 1:
        return inits
    sizes = [x0[n].size for n in names]

    def unflat(v: np.ndarray) -> dict[str, np.ndarray]:
        out, i = {}, 0
        for n, sz in zip(names, sizes):
            out[n] = v[i:i + sz].reshape(x0[n].shape)
            i += sz
        return out

    flat0 = np.concatenate([x0[n].ravel() for n in names])
    try:
        # Diagonal of the -logp Hessian from central differences of the analytic gradient
        # (celerite2's op has no second derivative, so pytensor cannot build the Hessian).
        # The step is refined twice to 0.2 sigma so that it probes the local curvature.
        dlogp = model.compile_dlogp(vars=model.free_RVs, jacobian=True)
        h = 1e-6 * np.maximum(1.0, np.abs(flat0))
        diag = np.full(flat0.size, np.nan)
        for _ in range(3):
            for j in range(flat0.size):
                e = np.zeros_like(flat0)
                e[j] = h[j]
                gp_ = np.asarray(dlogp(unflat(flat0 + e))).ravel()[j]
                gm_ = np.asarray(dlogp(unflat(flat0 - e))).ravel()[j]
                diag[j] = -(gp_ - gm_) / (2.0 * h[j])
            ok = np.isfinite(diag) & (diag > 0)
            h = np.where(ok, 0.2 / np.sqrt(np.where(ok, diag, 1.0)), h)
    except Exception as exc:  # noqa: BLE001
        # never fall back to blind jitter: unscaled steps are days for period/t0
        log.warning("Curvature at MAP unavailable (%s); all chains start at the MAP", exc)
        return inits * chains
    with np.errstate(divide="ignore", invalid="ignore"):
        # non-positive curvature (not at a maximum along that axis): leave the parameter at the MAP
        sigma = np.where(np.isfinite(diag) & (diag > 0), 1.0 / np.sqrt(diag), 0.0)
    if not np.any(sigma > 0):
        log.warning("No positive curvature at the MAP; all chains start at the MAP")
    step_flat = np.minimum(scale * sigma, max_step)
    steps, i = {}, 0
    for n in names:
        sz = x0[n].size
        steps[n] = step_flat[i:i + sz].reshape(x0[n].shape)
        i += sz

    logp = model.compile_logp(jacobian=True)
    for c in range(1, chains):
        for _ in range(max_tries):
            x = {n: x0[n] + steps[n] * rng.standard_normal(x0[n].shape) for n in names}
            if np.isfinite(logp(x)):
                inits.append(constrained(x))
                break
        else:
            log.warning("No finite dispersed start for chain %d after %d tries; using the MAP", c, max_tries)
            inits.append(constrained(x0))
    return inits


class SamplerProgress:
    """``pm.sample`` callback that logs per-chain draw counts with timestamps.

    In batch jobs the progress bar is not visible in the log, so a healthy but slow run
    looks stuck. This logs each chain every ``every`` (fraction of tune + draws) and when it
    finishes, with the number of divergences after tuning so far.
    """

    def __init__(self, chains: int, tune: int, draws: int, every: float = 0.1):
        import time

        self._time = time.monotonic
        self.total = tune + draws
        self.step = max(1, int(round(every * self.total)))
        self.counts = [0] * chains
        self.divergences = [0] * chains
        self.start = self._time()

    def __call__(self, trace: Any = None, draw: Any = None) -> None:
        c = int(draw.chain)
        self.counts[c] += 1
        stats = draw.stats[0] if isinstance(draw.stats, (list, tuple)) and draw.stats else draw.stats
        if not draw.tuning and isinstance(stats, dict) and stats.get("diverging"):
            self.divergences[c] += 1
        n = self.counts[c]
        if n % self.step == 0 or n == self.total:
            elapsed = self._time() - self.start
            log.info("NUTS chain %d: %d/%d (%s), %d divergences, %.0f s elapsed",
                     c, n, self.total, "tune" if draw.tuning else "draw", self.divergences[c], elapsed)


def run_transit_fit(
    data: FitData,
    planets: list[dict[str, Any]],
    stellar: dict[str, Any] | None,
    *,
    chains: int = 4,
    draws: int = 1500,
    tune: int = 1500,
    target_accept: float = 0.95,
    eccentric: bool = False,
    density_prior: bool = True,
    gp_kernel: str = "SHO",
    ppc_draws: int = 200,
    cores: int | None = None,
    random_seed: int | None = 42,
    progressbar: bool = True,
    nuts_init: str = "adapt_full",
    gp_prior: str = "window",
    window_half: float | None = None,
    init_dispersion: float = 2.0,
    progress_log_every: float = 0.1,
) -> tuple[Any, dict[str, Any]]:
    """Fit the v2 model. Returns (posterior DataTree/InferenceData, model_outputs).

    ``nuts_init="adapt_full"`` adapts a dense mass matrix, which handles the
    strong P–t0 and k–b–T14 correlations with far fewer leapfrog steps than
    a diagonal one.

    ``init_dispersion`` > 0 starts chains 1..n-1 at over-dispersed points around the MAP
    (:func:`dispersed_inits`), so that R-hat can detect multimodality such as grazing versus
    full transit; 0 restores identical starts at the MAP.
    """
    import pymc as pm

    model, info = build_model(data, planets, stellar, eccentric=eccentric,
                              density_prior=density_prior, gp_kernel=gp_kernel,
                              gp_prior=gp_prior, window_half=window_half)
    log.info("Model: %d planet(s), %d cadences, %d sector(s), eccentric=%s, density prior=%s",
             info["npl"], len(data), data.n_sectors, eccentric, info["rho_prior"] is not None)

    map_point = find_map(model, info)
    free_names = [rv.name for rv in model.free_RVs]
    if init_dispersion and chains > 1:
        initvals: Any = dispersed_inits(model, map_point, chains, random_seed=random_seed,
                                        scale=init_dispersion)
    else:
        initvals = {n: map_point[n] for n in free_names if n in map_point}
    keep = [n for n in model.named_vars if n not in TRACE_EXCLUDE and not n.startswith("lc_pred")
            and n != "obs" and n in {v.name for v in model.free_RVs + model.deterministics}]

    with model:
        idata = pm.sample(
            draws=draws, tune=tune, chains=chains,
            cores=min(chains, cores or available_cpus()),
            target_accept=target_accept, init=nuts_init, initvals=initvals,
            var_names=keep, random_seed=random_seed, progressbar=progressbar,
            callback=SamplerProgress(chains, tune, draws, progress_log_every) if progress_log_every else None,
            idata_kwargs={"log_likelihood": False},
        )
        outputs = posterior_curves(model, idata, data, info, ppc_draws=ppc_draws,
                                   random_seed=random_seed)
    outputs["priors"] = info["priors"]
    outputs["sampler"] = {"chains": chains, "draws": draws, "tune": tune, "target_accept": target_accept,
                          "nuts_init": nuts_init, "random_seed": random_seed,
                          "init_dispersion": init_dispersion}
    outputs["map"] = {k: np.asarray(v).tolist() for k, v in map_point.items() if not k.endswith("__")}
    return idata, outputs


def posterior_curves(model: Any, idata: Any, data: FitData, info: dict[str, Any], *,
                     ppc_draws: int = 200, random_seed: int | None = 42) -> dict[str, Any]:
    """Recompute per-cadence and phase-grid model curves on thinned draws."""
    import pymc as pm

    post = idata["posterior"] if not hasattr(idata, "posterior") else idata.posterior
    n_chain = post.sizes["chain"]
    n_draw = post.sizes["draw"]
    per_chain = max(1, int(math.ceil(ppc_draws / n_chain)))
    stride = max(1, n_draw // per_chain)
    thin = post.isel(draw=slice(None, None, stride))
    npl = info["npl"]
    names = ["light_curves", "gp_pred"] + [f"lc_pred_p{i}" for i in range(npl)]
    pp = pm.sample_posterior_predictive(thin, model=model, var_names=names, progressbar=False,
                                        random_seed=random_seed)
    ppg = pp["posterior_predictive"] if not hasattr(pp, "posterior_predictive") else pp.posterior_predictive

    def flat(name):
        a = np.asarray(ppg[name].values)
        return a.reshape((-1,) + a.shape[2:])

    lcs = flat("light_curves")                       # (S, N, npl) ppt
    gp = flat("gp_pred")                             # (S, N)
    mean_s = np.asarray(thin["mean_flux"].values).reshape(-1, data.n_sectors)  # (S, ns)
    mean_pt = mean_s[:, data.sector_index]          # (S, N)
    transit = lcs.sum(axis=-1)
    full = transit + mean_pt + gp

    out: dict[str, Any] = {
        "time": data.time,
        "flux": data.flux,
        "flux_err": data.flux_err,
        "sector_index": data.sector_index,
        "sectors": list(data.sectors),
        "n_total_cadences": data.n_total,
        "n_fit_cadences": len(data),
        "transit_model": 1.0 + np.median(transit, axis=0) / 1e3,
        "gp_model": np.median(gp + mean_pt, axis=0) / 1e3,      # systematics: GP + sector offset
        "flux_model": 1.0 + np.median(full, axis=0) / 1e3,
        "detrended_flux": data.flux - np.median(gp + mean_pt, axis=0) / 1e3,
    }
    out["residuals"] = data.flux - out["flux_model"]
    out["phase_grid_half_t14"] = info["phase_half_t14"]
    for i in range(npl):
        out[f"light_curve_p{i}"] = 1.0 + np.median(lcs[..., i], axis=0) / 1e3
        pred = flat(f"lc_pred_p{i}")
        q = np.percentile(pred, [2.5, 16, 50, 84, 97.5], axis=0)
        for lab, row in zip(("02", "16", "50", "84", "97"), q):
            out[f"pred_{lab}_p{i}"] = 1.0 + row / 1e3
        t14_i = float(info["init"]["t14"][i])
        out[f"phase_grid_p{i}"] = np.linspace(-PHASE_GRID_HALF_T14, PHASE_GRID_HALF_T14, N_PHASE) * max(t14_i, 0.02)
        out[f"depth_model_ppm_p{i}"] = float(-np.median(pred.min(axis=1)) * 1e3)
    return out
