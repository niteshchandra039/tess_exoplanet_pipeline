"""TIC, Gaia DR3 and isochrone stellar characterisation."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from tess_pipeline.exceptions import GaiaQueryError
from tess_pipeline.utils.logging import get_logger

if TYPE_CHECKING:
    from tess_pipeline.config import PipelineConfig
    from tess_pipeline.results import PipelineResults

log = get_logger(__name__)


class StellarStage:
    """Query TIC v8.2 and Gaia DR3, then derive stellar parameters.

    Order: TIC (gives T_mag and 2MASS photometry) → Gaia DR3 (target matched
    on T_mag, plus neighbours within 3 TESS pixels) → characterisation
    (isochrone fit if available, otherwise catalogue merge with a quality flag).
    """

    def __init__(self, config: PipelineConfig, results: PipelineResults) -> None:
        self.config = config
        self.results = results
        self.gaia_params: dict[str, Any] = {}
        self.tic_params: dict[str, Any] | None = None
        self._tic_tried = False   # a failed TIC lookup is not repeated by later stages

    def query_tic(self) -> dict[str, Any] | None:
        """TIC v8.2 row from MAST, falling back to the VizieR mirrors."""
        from tess_pipeline.catalogs.stellar import query_tic

        tic_id = self.results.target["tic_id"]
        self.tic_params = query_tic(tic_id)
        self._tic_tried = True
        if self.tic_params is None:
            log.warning("No TIC v8.2 parameters retrieved for TIC %s", tic_id)
        return self.tic_params

    def query_gaia(self) -> dict[str, Any]:
        """Gaia DR3 target and neighbours."""
        if not self._tic_tried:
            self.query_tic()
        target_info = self.results.target
        tic_id = target_info["tic_id"]
        tmag = (self.tic_params or {}).get("tmag")
        log.info("Querying Gaia DR3 (target + neighbours within 3 TESS pixels)")
        from tess_pipeline.catalogs.gaia import query_gaia

        try:
            self.gaia_params = query_gaia(
                ra=target_info.get("ra"), dec=target_info.get("dec"), tic_id=tic_id, tmag=tmag
            )
        except GaiaQueryError as exc:
            log.warning("Gaia query failed; continuing without Gaia: %s", exc)
            self.gaia_params = {"neighbours": []}
        self.gaia_params["tic_id"] = tic_id
        if self.gaia_params.get("ra") is None:
            self.gaia_params["ra"] = target_info.get("ra")
            self.gaia_params["dec"] = target_info.get("dec")
        self.results.gaia = {k: v for k, v in self.gaia_params.items()}
        return self.gaia_params

    def characterize(self) -> dict[str, Any]:
        """Derive R★, M★, ρ★ (isochrone or catalogue) with provenance."""
        if not self.gaia_params:
            self.query_gaia()
        log.info("Running stellar characterisation (method=%s)", self.config.stellar_method)
        from tess_pipeline.catalogs.stellar import characterize_star

        stellar = characterize_star(
            self.gaia_params, method=self.config.stellar_method,
            # {} (not None) when the TIC lookup already failed, so it is not repeated
            tic_params=self.tic_params if (self.tic_params is not None or not self._tic_tried) else {},
        )
        self.results.stellar = stellar
        return stellar

    def query_sdss(self) -> dict[str, Any] | None:
        """SDSS RV lookup (disabled)."""
        self.results.rv = None
        return None
