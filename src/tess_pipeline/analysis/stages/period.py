"""Archive period lookup and TLS/BLS period search."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from tess_pipeline.utils.logging import get_logger

if TYPE_CHECKING:
    from tess_pipeline.config import PipelineConfig
    from tess_pipeline.results import PipelineResults

log = get_logger(__name__)


class PeriodStage:
    """Look up a known period and/or run TLS/BLS detection."""

    def __init__(self, config: PipelineConfig, results: PipelineResults) -> None:
        self.config = config
        self.results = results
        self.archive_period: float | None = None
        self.archive_periods: list[dict[str, Any]] = []

    def lookup_archive(self) -> float | None:
        """Query NASA Exoplanet Archive or use a configured period override."""
        cfg = self.config
        tic_id = self.results.target["tic_id"]

        if cfg.period_override is not None:
            log.info("Using overridden period: %.6f d", cfg.period_override)
            self.archive_period = cfg.period_override
            self.archive_periods = [{
                "period": cfg.period_override,
                "epoch": None,
                "source": "override",
            }]
            self.results.period = {"value": self.archive_period, "source": "override"}
            return self.archive_period

        log.info("Querying NASA Exoplanet Archive for TIC %s", tic_id)
        from tess_pipeline.catalogs.nasa_archive import query_archive_all

        archive_results = query_archive_all(tic_id)
        if archive_results:
            self.archive_periods = archive_results
            self.results.metadata["catalogue_ephemerides"] = [
                {k: r.get(k) for k in ("toi", "tfopwg_disp", "period", "period_err", "epoch",
                                       "epoch_err", "duration_hr", "depth_ppm", "rp_earth")}
                for r in archive_results
            ]
            self.archive_period = archive_results[0]["period"]
            self.results.period = {
                "value": self.archive_period,
                "source": "archive",
                "reference": archive_results[0].get("reference", ""),
                "epoch": archive_results[0].get("epoch"),
                "all_periods": [r["period"] for r in archive_results]
            }
            log.info(
                "Archive periods found: %d planets (Primary: %.6f d)",
                len(archive_results),
                self.archive_period,
            )
            
            # Dynamically adjust max_planets if it's smaller than the archive list
            from tess_pipeline.constants import DEFAULT_MAX_PLANETS
            if cfg.max_planets == DEFAULT_MAX_PLANETS and len(archive_results) > DEFAULT_MAX_PLANETS:
                log.info("No max_planets provided; defaulting to number of literature entries (%d)", len(archive_results))
                cfg.max_planets = len(archive_results)
            elif cfg.max_planets < len(archive_results):
                log.info("Increasing max_planets from %d to %d to accommodate all literature entries", cfg.max_planets, len(archive_results))
                cfg.max_planets = len(archive_results)
                
        return self.archive_period

    def search(self) -> dict[str, Any]:
        """Refine catalogue ephemerides, then search the residual light curve for more signals."""
        cfg = self.config
        lc = self.results.lightcurve
        if lc is None:
            raise RuntimeError("Call load_lightcurves() and preprocess() before search_period()")

        from tess_pipeline.transit.detection import mask_transits, search_multiple_planets, search_period
        from tess_pipeline.utils.timeconv import shift_epoch_near

        stellar = self.results.stellar or None
        detections: list[dict[str, Any]] = []
        masked = lc.copy()
        t_mid = float(lc.time.value.mean())
        is_override = self.results.period.get("source") == "override" if self.results.period else False

        for i, arch in enumerate(self.archive_periods):
            p_arch = arch["period"]
            half = max(min(0.01, 0.002 * p_arch), 5 * (arch.get("period_err") or 0.0))
            log.info("Refining %s ephemeris %d: P=%.6f d (±%.4f d window)",
                     "override" if is_override else "TOI", i + 1, p_arch, half)
            try:
                det = search_period(masked, method=cfg.search_method,
                                    period_min=max(cfg.period_min, p_arch - half),
                                    period_max=min(cfg.period_max, p_arch + half),
                                    stellar=stellar, is_archive=True)
                if is_override:
                    det["period"] = p_arch
                det["source"] = "override" if is_override else "toi-refined"
            except Exception as exc:  # noqa: BLE001
                epoch = arch.get("epoch")
                if epoch is None:
                    log.error("TLS refinement failed and no catalogue epoch for signal %d: %s", i + 1, exc)
                    continue
                log.warning("TLS refinement failed (%s); using the catalogue ephemeris", exc)
                det = {
                    "period": p_arch,
                    "epoch": shift_epoch_near(epoch, p_arch, t_mid),
                    "duration_hr": arch.get("duration_hr"),
                    "depth": (arch.get("depth_ppm") or 0.0) * 1e-6 or None,
                    "method": "catalogue",
                    "sde": None, "snr": None, "fap": None,
                    "search_window": None,
                    "source": "toi-ephemeris",
                }
            for key in ("toi", "tfopwg_disp", "duration_hr", "depth_ppm"):
                if arch.get(key) is not None:
                    det[f"catalogue_{key}"] = arch[key]
            if det.get("duration_hr") is None and arch.get("duration_hr"):
                det["duration_hr"] = arch["duration_hr"]
            detections.append(det)
            masked = mask_transits(masked, det["period"], det["epoch"], det.get("duration_hr"))

        n_extra = cfg.max_planets - len(detections)
        if n_extra > 0:
            log.info("Blind search for up to %d additional signal(s)", n_extra)
            detections.extend(search_multiple_planets(
                masked, method=cfg.search_method, period_min=cfg.period_min,
                period_max=cfg.period_max, stellar=stellar, max_planets=n_extra,
                sde_threshold=cfg.sde_threshold,
            ))

        self.results.metadata["detections"] = detections
        if not detections:
            raise RuntimeError("No transit signal: no catalogue ephemeris and no blind detection.")
        self.results.detection = detections[0]
        self.results.period = {
            "value": detections[0]["period"],
            "source": "override" if is_override else detections[0].get("source", "search"),
        }
        log.info("Ephemerides ready for %d signal(s)", len(detections))
        return self.results.detection

    @property
    def best_period(self) -> float:
        if not self.results.period:
            raise RuntimeError("No period available; run lookup_archive() or search() first")
        return self.results.period["value"]
