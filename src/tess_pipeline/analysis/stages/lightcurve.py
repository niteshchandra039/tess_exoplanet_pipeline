"""Download or load TESS light curves and preprocess them."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from tess_pipeline.utils.logging import get_logger

if TYPE_CHECKING:
    from tess_pipeline.config import PipelineConfig
    from tess_pipeline.results import PipelineResults

log = get_logger(__name__)


class LightCurveStage:
    """Load raw light curves and preprocess into a single stitched curve."""

    def __init__(self, config: PipelineConfig, results: PipelineResults) -> None:
        self.config = config
        self.results = results
        self.raw_collection: Any = None

    def load(self) -> Any:
        """Download from MAST or load local FITS files."""
        cfg = self.config
        tic_id = self.results.target["tic_id"]

        if cfg.lightcurve_source == "fits":
            log.info("Loading TESS light curves from local FITS files")
            from tess_pipeline.data.download import load_lightcurves_from_fits

            self.raw_collection = load_lightcurves_from_fits(
                cfg.lightcurve_fits,
                sectors=cfg.sectors,
                quality_bitmask=cfg.quality_bitmask,
            )
        else:
            log.info("Downloading TESS data for TIC %s", tic_id)
            from tess_pipeline.data.download import download_lightcurves

            self.raw_collection = download_lightcurves(
                tic_id,
                author=cfg.author,
                cadence=cfg.cadence,
                sectors=cfg.sectors,
                force_download=cfg.force_download,
                quality_bitmask=cfg.quality_bitmask,
            )

        # Record the actual sector numbers loaded in results metadata!
        def get_sector_from_lc(lc: Any) -> int | None:
            if hasattr(lc, "meta") and lc.meta is not None:
                for k in ("SECTOR", "sector"):
                    if k in lc.meta and lc.meta[k] is not None:
                        try:
                            return int(lc.meta[k])
                        except (ValueError, TypeError):
                            pass
            if hasattr(lc, "sector") and lc.sector is not None:
                try:
                    return int(lc.sector)
                except (ValueError, TypeError):
                    pass
            return None

        actual_sectors = []
        for lc in self.raw_collection:
            sec = get_sector_from_lc(lc)
            if sec is not None:
                actual_sectors.append(sec)
        
        actual_sectors = sorted(list(set(actual_sectors)))
        self.results.metadata["sectors_used"] = actual_sectors
        # Keep the per-sector PDCSAP light curves: the transit fit uses them
        # directly (no pre-flattening); the flattened curve is only for TLS.
        self.results.lightcurve_collection = self.raw_collection
        log.info("Loaded light curves for sector(s): %s", actual_sectors)

        return self.raw_collection

    def preprocess(self) -> Any:
        """Sigma-clip, stitch, and flatten the loaded light curves."""
        if self.raw_collection is None:
            raise RuntimeError("Call load() before preprocess()")

        cfg = self.config
        log.info("Preprocessing light curves")
        
        # Stitch and save raw light curve for recreation
        try:
            import lightkurve as lk
            cleaned_raw = [c.remove_nans() for c in self.raw_collection]
            self.results.lightcurve_raw = lk.LightCurveCollection(cleaned_raw).stitch()
        except Exception as exc:
            log.warning("Could not store raw light curve: %s", exc)

        from tess_pipeline.data.preprocess import preprocess

        # Extract period and epoch if they were found during archive lookup, override, or search
        period = None
        epoch = None
        if self.results.period:
            period = self.results.period.get("value")
            epoch = self.results.period.get("epoch")
        if self.results.detection:
            if period is None:
                period = self.results.detection.get("period")
            if epoch is None:
                epoch = self.results.detection.get("epoch")

        import os
        tic_id = str(self.results.target.get("tic_id", "unknown"))
        plots_dir = os.path.join(cfg.output_dir, f"TIC {tic_id}", "plots")

        lc = preprocess(
            self.raw_collection,
            period=period,
            epoch=epoch,
            ephemerides=self.results.metadata.get("catalogue_ephemerides"),
            sigma_clip_lower=cfg.sigma_clip_lower,
            sigma_clip_upper=cfg.sigma_clip_upper,
            flatten_window_length=cfg.flatten_window_length,
            flatten_polyorder=cfg.flatten_polyorder,
            flatten_break_tolerance=cfg.flatten_break_tolerance,
            save_plots=cfg.plots,
            output_dir=plots_dir,
        )
        self.results.lightcurve = lc
        return lc
