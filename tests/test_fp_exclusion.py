"""SCI-002 policy regressions (decision 9 Dec 2026): TFOPWG FP/FA signals on an APC host are
not fitted; their transits are masked from refinement, the blind search, the fit windows and
the occultation test."""

from __future__ import annotations

from types import SimpleNamespace

import lightkurve as lk
import numpy as np

from tess_pipeline.analysis.stages import period as period_stage

APC = {"toi": "5478.01", "tfopwg_disp": "APC", "period": 3.0, "period_err": 1e-5, "epoch": 1500.5,
       "epoch_err": 1e-3, "duration_hr": 2.0, "depth_ppm": 3000.0, "rp_earth": 10.0}
FP = {"toi": "5478.02", "tfopwg_disp": "FP", "period": 7.3, "period_err": 1e-5, "epoch": 1502.1,
      "epoch_err": 1e-3, "duration_hr": 3.0, "depth_ppm": 8000.0, "rp_earth": 15.0}


def _stage(monkeypatch, lc=None):
    from tess_pipeline.catalogs import nasa_archive

    monkeypatch.setattr(nasa_archive, "query_archive_all", lambda _tic: [dict(APC), dict(FP)])
    cfg = SimpleNamespace(period_override=None, max_planets=2, search_method="tls", period_min=0.5,
                          period_max=20.0, sde_threshold=9.0)
    res = SimpleNamespace(target={"tic_id": 95122849}, metadata={}, period=None, stellar=None,
                          lightcurve=lc, detection=None)
    return period_stage.PeriodStage(cfg, res), res


def test_fp_not_fitted_but_recorded(monkeypatch):
    st, res = _stage(monkeypatch)
    st.lookup_archive()
    assert [a["toi"] for a in st.archive_periods] == ["5478.01"]
    assert [e["toi"] for e in res.metadata["excluded_catalogue_signals"]] == ["5478.02"]
    # both stay protected from the flattening filter
    assert {e["toi"] for e in res.metadata["catalogue_ephemerides"]} == {"5478.01", "5478.02"}


def test_fp_transits_masked_before_refinement_and_blind_search(monkeypatch):
    t = np.arange(1500.0, 1527.0, 2 / 1440)
    lc = lk.LightCurve(time=t, flux=np.ones_like(t), flux_err=np.full_like(t, 1e-3))
    st, res = _stage(monkeypatch, lc)
    st.lookup_archive()
    seen = []

    def fake_search(lc_in, **kw):
        seen.append(lc_in.time.value)
        return {"period": 3.0, "epoch": 1500.5, "duration_hr": 2.0, "depth": 3e-3, "sde": 20.0}

    from tess_pipeline.transit import detection
    monkeypatch.setattr(detection, "search_period", fake_search)
    monkeypatch.setattr(detection, "search_multiple_planets", lambda lc_in, **kw: seen.append(lc_in.time.value) or [])
    st.search()
    ph_fp = (t - FP["epoch"] + 0.5 * FP["period"]) % FP["period"] - 0.5 * FP["period"]
    in_fp = t[np.abs(ph_fp) < 0.5 * FP["duration_hr"] / 24]
    assert len(seen) == 2 and len(in_fp) > 0
    for times in seen:                      # refinement input and blind-search input
        assert not np.isin(in_fp, times).any()


def test_fit_windows_drop_fp_cadences():
    from tess_pipeline.data.windows import build_fit_data

    t = np.arange(1500.0, 1560.0, 2 / 1440)
    lc = lk.LightCurve(time=t, flux=np.ones_like(t), flux_err=np.full_like(t, 1e-3))
    lc.meta["SECTOR"] = 1
    eph = [{"period": APC["period"], "epoch": APC["epoch"], "duration_hr": APC["duration_hr"]}]
    full = build_fit_data([lc], eph, window_t14=3, window_min_days=0.3)
    cut = build_fit_data([lc], eph, window_t14=3, window_min_days=0.3, exclude_ephemerides=[FP], exclude_scale=2.0)
    ph = (cut.time - FP["epoch"] + 0.5 * FP["period"]) % FP["period"] - 0.5 * FP["period"]
    assert len(cut) < len(full)
    assert np.all(np.abs(ph) >= FP["duration_hr"] / 24)
