"""Regressions for the TOI-1179.01 v2-check failure (9 Dec 2026): TLS returned T14 = 0.17 h
against the catalogue 1.04 h, the too-narrow mask left the transit in the data, and the blind
search accepted the same signal as a second planet."""

from __future__ import annotations

from types import SimpleNamespace

import lightkurve as lk
import numpy as np
import pytest

from tess_pipeline.analysis.stages import period as period_stage
from tess_pipeline.transit import detection
from tess_pipeline.transit.detection import is_duplicate_signal

A = {"period": 1.261532, "epoch": 1683.4191, "duration_hr": 1.039}


@pytest.mark.parametrize("new, dup", [
    ({"period": 1.261535, "epoch": 1683.4118, "duration_hr": 0.16}, True),            # same signal
    ({"period": 2.523050, "epoch": 1684.6737, "duration_hr": 0.20}, True),            # 2 P alias, coinciding
    ({"period": 0.630766, "epoch": 1683.4140, "duration_hr": 0.13}, True),            # P / 2 alias
    ({"period": 2.523050, "epoch": 1683.4191 + 0.63, "duration_hr": 1.0}, False),     # 2 P, other phase
    ({"period": 3.9, "epoch": 1683.0, "duration_hr": 2.0}, False),                    # unrelated
])
def test_is_duplicate_signal(new, dup):
    assert is_duplicate_signal(new, A) is dup


def test_blind_search_rejects_duplicate_and_continues(monkeypatch):
    t = np.arange(1680.0, 1700.0, 2 / 1440)
    lc = lk.LightCurve(time=t, flux=np.ones_like(t), flux_err=np.full_like(t, 1e-3))
    hits = iter([{"period": 1.261535, "epoch": 1683.4118, "duration_hr": 0.16, "sde": 106.0},
                 {"period": 4.7, "epoch": 1681.2, "duration_hr": 2.0, "sde": 15.0}])
    monkeypatch.setattr(detection, "search_period", lambda *a, **k: next(hits))
    monkeypatch.setattr(detection, "_resolve_alias", lambda lc_, broad, **k: dict(broad))
    out = detection.search_multiple_planets(lc, max_planets=2, known=[A])
    assert [round(d["period"], 1) for d in out] == [4.7]


def test_refinement_keeps_catalogue_duration_when_tls_disagrees(monkeypatch):
    from tess_pipeline.catalogs import nasa_archive

    rec = {"toi": "1179.01", "tfopwg_disp": "APC", "period": 1.261532, "period_err": 1e-6,
           "epoch": 1683.4191, "epoch_err": 1e-3, "duration_hr": 1.039, "depth_ppm": 2841.0, "rp_earth": 8.7}
    monkeypatch.setattr(nasa_archive, "query_archive_all", lambda _tic: [dict(rec)])
    t = np.arange(1680.0, 1700.0, 2 / 1440)
    lc = lk.LightCurve(time=t, flux=np.ones_like(t), flux_err=np.full_like(t, 1e-3))
    cfg = SimpleNamespace(period_override=None, max_planets=2, search_method="tls", period_min=0.5,
                          period_max=20.0, sde_threshold=9.0)
    res = SimpleNamespace(target={"tic_id": 148914726}, metadata={}, period=None, stellar=None,
                          lightcurve=lc, detection=None)
    st = period_stage.PeriodStage(cfg, res)
    st.lookup_archive()
    blind_inputs = []
    monkeypatch.setattr(detection, "search_period",
                        lambda *a, **k: {"period": 1.261522, "epoch": 1683.4191, "duration_hr": 0.17,
                                         "depth": 1.5e-3, "sde": 6.7})
    monkeypatch.setattr(detection, "search_multiple_planets",
                        lambda lc_in, **k: blind_inputs.append((lc_in.time.value, k.get("known"))) or [])
    st.search()
    det = res.metadata["detections"][0]
    assert det["duration_hr"] == pytest.approx(1.039) and det["duration_hr_tls"] == pytest.approx(0.17)
    times, known = blind_inputs[0]
    ph = (times - rec["epoch"] + 0.5 * rec["period"]) % rec["period"] - 0.5 * rec["period"]
    assert np.all(np.abs(ph) > 0.5 * 1.039 / 24)          # whole catalogue transit masked
    assert known and known[0]["period"] == pytest.approx(1.261522)
