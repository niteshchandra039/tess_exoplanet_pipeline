"""Bayesian transit fitting and derived planet parameters."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from tess_pipeline.utils.logging import get_logger

if TYPE_CHECKING:
    from tess_pipeline.config import PipelineConfig
    from tess_pipeline.results import PipelineResults

log = get_logger(__name__)



class InferenceStage:
    """Run MCMC transit fits or fast batman-only models."""

    def __init__(self, config: PipelineConfig, results: PipelineResults) -> None:
        self.config = config
        self.results = results

    def fit_transit(self, *, period: float) -> Any:
        """Run the configured inference backend."""
        cfg = self.config
        lc = self.results.lightcurve
        stellar = self.results.stellar
        if lc is None:
            raise RuntimeError("Light curve required; run preprocess() first")

        if cfg.inference and cfg.inference_backend == "exoplanet":
            from tess_pipeline.inference.deps import check_inference_installed

            check_inference_installed()
            from tess_pipeline.data.windows import build_fit_data
            from tess_pipeline.inference.transit_model import run_transit_fit

            detections = self.results.metadata.get("detections", []) or [self.results.detection]
            fit_dets = [d for d in detections
                        if d.get("source") in ("toi-refined", "toi-ephemeris", "override")
                        or (d.get("sde") or 0.0) >= cfg.sde_threshold]
            skipped = len(detections) - len(fit_dets)
            if skipped:
                log.info("Not fitting %d blind detection(s) below SDE %.1f", skipped, cfg.sde_threshold)
            ephems = [{"period": d["period"], "epoch": d["epoch"], "duration_hr": d.get("duration_hr"),
                       "depth": d.get("depth")} for d in fit_dets]

            collection = self.results.lightcurve_collection
            if collection is None:
                log.warning("Per-sector PDCSAP light curves unavailable; fitting the flattened light curve")
                collection = [lc]
            from tess_pipeline.analysis.stages.period import EXCLUDED_MASK_WIDTH

            excluded = self.results.metadata.get("excluded_catalogue_signals") or []
            data = build_fit_data(collection, ephems, window_t14=cfg.window_t14,
                                  window_min_days=cfg.window_min_days,
                                  exclude_ephemerides=excluded, exclude_scale=EXCLUDED_MASK_WIDTH)
            posterior, model_outputs = run_transit_fit(
                data, ephems, stellar,
                chains=cfg.chains, draws=cfg.draws, tune=cfg.tune,
                target_accept=cfg.target_accept, eccentric=cfg.eccentric,
                gp_kernel=cfg.gp_kernel, ppc_draws=cfg.ppc_draws,
                window_half=max(max(cfg.window_t14 * (e.get("duration_hr") or 3.0) / 24.0,
                                    cfg.window_min_days) for e in ephems),
            )
            self.results.posterior = posterior
            self.results.model = model_outputs
            self.results.metadata["fit"] = {
                "model": "v2 transit+GP on PDCSAP transit windows",
                "n_planets": len(ephems),
                "n_cadences_fit": int(len(data)),
                "n_cadences_total": int(data.n_total),
                "sectors": list(data.sectors),
                "eccentric": cfg.eccentric,
                "density_prior": bool(stellar and stellar.get("rho_star") and stellar.get("rho_star_err")),
                "window_t14": cfg.window_t14,
                "window_min_days": cfg.window_min_days,
                "excluded_signals_masked": [e.get("toi") for e in excluded],
                "priors": model_outputs.get("priors"),
                "sampler": model_outputs.get("sampler"),
            }
            return posterior

        if cfg.inference and cfg.inference_backend == "batman_only":
            log.info("Using batman analytic fit (no MCMC)")
            from tess_pipeline.transit.batman_model import quick_batman_fit

            batman_result = quick_batman_fit(lc, period, stellar)
            self.results.model = batman_result
            self.results.planet = batman_result.get("planet_params", {})
            return batman_result

        if cfg.inference and cfg.inference_backend == "phoebe":
            log.info("Using PHOEBE 2 modeling backend")
            from tess_pipeline.transit.phoebe_model import run_phoebe_fit
            import numpy as np

            rv_times = np.asarray(cfg.rv_times) if cfg.rv_times else None
            rv_vals = np.asarray(cfg.rv_vals) if cfg.rv_vals else None
            rv_errs = np.asarray(cfg.rv_errs) if cfg.rv_errs else None

            phoebe_result = run_phoebe_fit(
                lc,
                period=period,
                stellar=stellar,
                rv_times=rv_times,
                rv_vals=rv_vals,
                rv_errs=rv_errs,
                input_is_magnitude=cfg.input_is_magnitude,
            )
            self.results.model = phoebe_result
            self.results.planet = phoebe_result.get("planet_params", {})
            return phoebe_result

        log.info("Inference disabled; skipping transit fit")
        return None

    def derive_planet_parameters(self) -> dict[str, Any]:
        """Compute physical planet parameters from the posterior."""
        if self.results.posterior is None:
            raise RuntimeError("Call fit_transit() before derive_planet_parameters()")

        from tess_pipeline.transit.parameters import derive_planet_parameters

        planets = derive_planet_parameters(self.results.posterior, self.results.stellar)
        if isinstance(planets, list):
            self.results.planets = planets
            if planets:
                self.results.planet = planets[0]
            else:
                self.results.planet = {}
        else:
            self.results.planet = planets
            self.results.planets = [planets]
        return self.results.planet

    def check_convergence(self) -> dict[str, Any]:
        """Run MCMC convergence diagnostics."""
        if self.results.posterior is None:
            raise RuntimeError("Call fit_transit() before check_convergence()")

        from tess_pipeline.inference.diagnostics import check_convergence

        diag = check_convergence(self.results.posterior)
        self.results.diagnostics = diag
        return diag
