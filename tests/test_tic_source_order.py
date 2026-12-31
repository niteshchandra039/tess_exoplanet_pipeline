"""TIC v8.2 lookup: MAST first, VizieR only as fallback, and a failed lookup is not repeated.

During the Dec 2026 CDS outage every VizieR mirror failed (two by 60 s timeouts), costing
~2.5 min per target before the MAST fallback ran.
"""

from __future__ import annotations

from unittest.mock import patch

from tess_pipeline.analysis.stages.stellar import StellarStage
from tess_pipeline.catalogs import stellar as st


class _Cfg:
    stellar_method = "catalog"


class _Res:
    def __init__(self) -> None:
        self.target = {"tic_id": 148914726, "ra": 100.0, "dec": -50.0}
        self.stellar = {}
        self.gaia = {}


MAST_ROW = {"teff": 4944.0, "teff_err": 121.6, "r_star": 0.775, "r_star_err": 0.049,
            "m_star": 0.81, "m_star_err": 0.092, "source": "MAST TIC v8.2"}


def test_mast_first_vizier_not_called_when_mast_succeeds():
    with patch.object(st, "query_tic_mast", return_value=MAST_ROW) as mast, \
         patch.object(st, "_query_vizier_tic") as viz:
        assert st.query_tic(148914726) is MAST_ROW
    mast.assert_called_once_with(148914726)
    viz.assert_not_called()


def test_vizier_fallback_when_mast_fails():
    viz_row = dict(MAST_ROW, source="VizieR (TIC v8.2)")
    with patch.object(st, "query_tic_mast", return_value=None), \
         patch.object(st, "_query_vizier_tic", return_value=viz_row) as viz:
        assert st.query_tic(148914726) is viz_row
    viz.assert_called_once_with(148914726)


def test_vizier_mirrors_use_short_timeout():
    seen = []

    class FakeVizier:
        def __init__(self, **kw):
            seen.append(kw)

        def query_constraints(self, **kw):
            raise ConnectionError("unreachable")

    with patch("astroquery.vizier.Vizier", FakeVizier):
        assert st._query_vizier_tic(148914726) is None
    assert len(seen) == len(st._VIZIER_MIRRORS)
    assert all(kw.get("timeout") == st.VIZIER_TIMEOUT <= 20 for kw in seen)


def test_failed_tic_lookup_is_not_repeated_by_later_stages():
    stage = StellarStage(_Cfg(), _Res())
    with patch.object(st, "query_tic", return_value=None) as q, \
         patch("tess_pipeline.catalogs.gaia.query_gaia", return_value={"r_star": 0.8}), \
         patch.object(st, "_query_simbad", return_value=None), \
         patch.object(st, "query_tic_mast") as mast, patch.object(st, "_query_vizier_tic") as viz:
        stage.query_tic()
        stage.query_gaia()
        stage.characterize()
    q.assert_called_once()
    mast.assert_not_called()
    viz.assert_not_called()
