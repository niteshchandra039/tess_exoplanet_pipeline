"""Per-target figures (v2): light curve, search, transit fit, vetting, corner."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from tess_pipeline.utils.logging import get_logger

if TYPE_CHECKING:
    from tess_pipeline.config import PipelineConfig
    from tess_pipeline.results import PipelineResults

log = get_logger(__name__)

# file-name prefixes, in the order a reader goes through a target
FIGURE_ORDER = {
    "raw": "01_raw",
    "flat": "02_flat",
    "tls_periodogram": "03_tls_periodogram",
    "lightcurve_model": "04_lightcurve_model",
    "transit_fit": "05_transit_fit",
    "vetting": "06_vetting",
    "corner": "07_corner",
}


class VisualizationStage:
    """Build the figures for one target; each figure is independent."""

    def __init__(self, config: PipelineConfig, results: PipelineResults) -> None:
        self.config = config
        self.results = results

    def _try(self, figures: dict[str, Any], name: str, fn: Any, *args: Any, **kw: Any) -> None:
        try:
            figures[name] = fn(*args, **kw)
        except Exception as exc:  # noqa: BLE001
            log.warning("Figure %r failed: %s", name, exc)

    def generate(self) -> dict[str, Any]:
        from tess_pipeline.visualization import lightcurve as vlc
        from tess_pipeline.visualization import periodogram as vper
        from tess_pipeline.visualization import publication as pub
        from tess_pipeline.visualization.style import mnras_style

        mnras_style()
        r = self.results
        figures: dict[str, Any] = {}
        tic_id = str(r.target.get("tic_id", "unknown"))
        secs = r.metadata.get("sectors_used", [])
        sectors_str = ", ".join(map(str, secs)) if secs else "all"

        ranges = vlc.sector_ranges(r)
        signals = vlc.signal_list(r)
        if r.lightcurve_raw is not None:
            self._try(figures, "raw", vlc.plot_raw_lightcurve, r.lightcurve_raw, tic_id=tic_id,
                      sectors_str=sectors_str, flat=r.lightcurve, sector_ranges=ranges, signals=signals)
        if r.lightcurve is not None:
            self._try(figures, "flat", vlc.plot_flattened_lightcurve, r.lightcurve, tic_id=tic_id,
                      sectors_str=sectors_str, sector_ranges=ranges, signals=signals)
        dets = r.metadata.get("detections", [])
        if any(d.get("tls_periods") or d.get("tls_periods_broad") for d in dets):
            self._try(figures, "tls_periodogram", vper.plot_tls_periodogram, dets, tic_id=tic_id,
                      sectors_str=sectors_str, full_search=r.metadata.get("full_search"),
                      residual_searches=r.metadata.get("residual_searches"),
                      catalogue=r.metadata.get("catalogue_ephemerides"),
                      sde_threshold=self.config.sde_threshold)

        if r.posterior is not None and r.model and "detrended_flux" in r.model:
            self._try(figures, "lightcurve_model", pub.plot_lightcurve_model, r)
            for i in range(len(r.planets)):
                self._try(figures, f"transit_fit_p{i}", pub.plot_transit_fit, r, planet=i)
                self._try(figures, f"corner_p{i}", pub.plot_corner, r, planet=i)
                if r.vetting:
                    self._try(figures, f"vetting_p{i}", pub.plot_vetting, r, planet=i)

        r.figures.update(figures)
        log.info("Generated %d figure(s)", len(figures))
        return figures


def figure_filename(name: str) -> str:
    """Map a figure key (e.g. 'transit_fit_p0') to its ordered file stem."""
    base, _, suffix = name.rpartition("_p")
    if base in FIGURE_ORDER and suffix.isdigit():
        return f"{FIGURE_ORDER[base]}_p{suffix}"
    return FIGURE_ORDER.get(name, name)
