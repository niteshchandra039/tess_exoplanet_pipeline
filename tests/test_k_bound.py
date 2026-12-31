"""SCI-006 regressions: the k prior admits 0.5 < k <= 1, and posterior mass at a prior edge is flagged."""

from __future__ import annotations

import numpy as np
import pytest

from tess_pipeline.vetting.disposition import classify
from tess_pipeline.vetting.shape import grazing_stats


def test_model_k_support_reaches_one():
    pytest.importorskip("exoplanet")
    import pymc as pm

    from tess_pipeline.data.windows import FitData
    from tess_pipeline.inference.transit_model import K_MAX, build_model

    assert K_MAX == 1.0
    t = np.arange(1500.0, 1503.0, 2 / 1440)
    data = FitData(t, np.ones_like(t), np.full_like(t, 1e-3), np.zeros(t.size, int), [1], [2 / 1440], t.size)
    model, _ = build_model(data, [{"period": 2.7, "epoch": 1500.4, "duration_hr": 2.7, "depth": 0.6}],
                           {"rho_star": 1.4, "rho_star_err": 0.2})
    rv = model["log_ror"]
    for k, finite in ((0.3, True), (0.6, True), (0.95, True), (1.05, False)):
        lp = pm.logp(rv, np.log([k])).eval()
        assert np.isfinite(lp).all() == finite, k
    # initial value follows a deep (60 per cent) eclipse instead of being clipped to 0.45
    from tess_pipeline.inference.transit_model import _planet_inits

    ror0 = _planet_inits([{"period": 2.7, "epoch": 1500.4, "duration_hr": 2.7, "depth": 0.6}], 1501.5)["ror"]
    assert ror0[0] == pytest.approx(np.sqrt(0.6), rel=1e-6)


def test_frac_k_near_bound_and_flag():
    rng = np.random.default_rng(0)
    k_edge = np.clip(rng.normal(0.93, 0.05, 4000), 0.5, 1.0)   # piled against k = 1
    k_free = rng.normal(0.1, 0.005, 4000)
    b = np.full(4000, 0.3)
    s_edge, s_free = grazing_stats(k_edge, b), grazing_stats(k_free, b)
    assert s_edge["frac_k_near_bound"] > 0.5 and s_free["frac_k_near_bound"] == 0.0
    base = {"stellar_quality": "catalog", "p_grazing": 0.1, "rp_earth": 5.0}
    assert "k_at_prior_bound" in classify({**base, **s_edge}, converged=True)["flags"]
    assert "k_at_prior_bound" not in classify({**base, **s_free}, converged=True)["flags"]
