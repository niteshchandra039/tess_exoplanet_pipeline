"""End-to-end recovery of an injected transit by the v2 model (slow: ~10-30 min).

Run with:  RUN_SLOW=1 PYTHONNOUSERSITE=1 python -m pytest tests/test_v2_model_slow.py
"""

from __future__ import annotations

import os

import numpy as np
import pytest

pytestmark = pytest.mark.skipif(not os.environ.get("RUN_SLOW"), reason="set RUN_SLOW=1 to run")


def test_injected_transit_recovered():
    xo = pytest.importorskip("exoplanet")
    from tess_pipeline.data.windows import FitData, window_mask
    from tess_pipeline.inference.transit_model import run_transit_fit

    rng = np.random.default_rng(3)
    P, t0, k, b, rho = 3.2, 1500.7, 0.09, 0.35, 1.2
    t = np.concatenate([np.arange(1490, 1517, 2 / 1440), np.arange(1518, 1545, 2 / 1440)])
    sec = (t > 1517.5).astype(int)
    orb = xo.orbits.KeplerianOrbit(period=P, t0=t0, b=b, rho_star=rho, ror=k)
    lc = xo.LimbDarkLightCurve(0.4, 0.2).get_light_curve(orbit=orb, r=k, t=t).eval()[:, 0]
    flux = 1 + lc + 4e-4 * np.sin(2 * np.pi * t / 2.7) + rng.normal(0, 8e-4, t.size)
    err = np.full(t.size, 8e-4)
    eph = [{"period": P + 0.0015, "epoch": t0 - 0.004, "duration_hr": 3.0, "depth": 0.007}]
    w = window_mask(t, eph, window_t14=3, window_min_days=0.3)
    data = FitData(t[w], flux[w], err[w], sec[w], [10, 11], [2 / 1440, 2 / 1440], n_total=t.size)

    idata, out = run_transit_fit(data, eph, {"rho_star": 1.25, "rho_star_err": 0.15}, chains=2,
                                 draws=300, tune=300, ppc_draws=40, progressbar=False, cores=2)
    post = idata.posterior

    def within(name, truth, nsig=4):
        x = post[name].values.ravel()
        return abs(np.median(x) - truth) < nsig * np.std(x) + 1e-9

    assert within("period", P)
    assert within("t0", t0)
    assert within("rp_r_star", k)
    assert within("rho_star", rho)
    assert out["depth_model_ppm_p0"] == pytest.approx(1e6 * k**2, rel=0.35)
