"""SCI-005 regression: NUTS chains start from distinct, finite, scale-aware points."""

from __future__ import annotations

import numpy as np
import pytest

pm = pytest.importorskip("pymc")


def _toy():
    with pm.Model() as m:
        period = pm.Normal("period", mu=3.2, sigma=1e-3)          # untransformed, narrow (days)
        b_frac = pm.Uniform("b_frac", 0.0, 1.0)                    # interval transform
        log_s = pm.Normal("log_s", 0.0, 2.0)
        pm.Normal("obs_p", mu=period, sigma=1e-4, observed=np.full(4, 3.2002))
        pm.Normal("obs_b", mu=b_frac, sigma=0.05, observed=np.full(4, 0.7))
        pm.Normal("obs_s", mu=0.0, sigma=pm.math.exp(log_s), observed=np.random.default_rng(0).normal(0, 0.5, 50))
        mp = pm.find_MAP(progressbar=False)
    return m, mp


def test_dispersed_inits_distinct_finite_and_scale_aware():
    from tess_pipeline.inference.transit_model import dispersed_inits

    m, mp = _toy()
    inits = dispersed_inits(m, mp, 4, random_seed=1)
    assert len(inits) == 4
    assert inits[0]["period"] == pytest.approx(mp["period"])          # chain 0 at the MAP
    periods = np.array([float(d["period"]) for d in inits])
    bfr = np.array([float(d["b_frac"]) for d in inits])
    assert len(np.unique(np.round(periods, 9))) == 4                  # all different
    # posterior sd of period is 5e-5 d: starts are a few sd away, never ~days (PyMC jitter+ is U(-1,1))
    assert np.all(np.abs(periods - mp["period"]) < 1e-3)
    assert np.all((bfr > 0) & (bfr < 1))
    logp = m.compile_logp()
    for d in inits:
        pt = m.initial_point()
        for rv in m.free_RVs:
            vv = m.rvs_to_values[rv]
            tr = m.rvs_to_transforms.get(rv)
            val = np.asarray(d[rv.name])
            pt[vv.name] = tr.forward(val, *rv.owner.inputs).eval() if tr is not None else val
        assert np.isfinite(logp(pt))


def test_dispersed_inits_reproducible_and_single_chain():
    from tess_pipeline.inference.transit_model import dispersed_inits

    m, mp = _toy()
    a = dispersed_inits(m, mp, 3, random_seed=7)
    b = dispersed_inits(m, mp, 3, random_seed=7)
    assert all(np.allclose(float(x["period"]), float(y["period"])) for x, y in zip(a, b))
    assert len(dispersed_inits(m, mp, 1)) == 1
