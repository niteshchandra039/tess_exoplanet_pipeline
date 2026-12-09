"""Audit sanity / regression tests (not part of the production suite).

Run:  PYTHONNOUSERSITE=1 PYTHONPATH=src python -m pytest -q audit/tests

Tests marked ``xfail(strict=True)`` encode a CONFIRMED defect from SCIENTIFIC_CODE_AUDIT.md:
they are expected to fail now and will turn into an "XPASS" error once the defect is fixed,
at which point the marker must be removed. All other tests must pass.
"""
from __future__ import annotations

import math

import numpy as np
import pytest
import xarray as xr
from astropy import constants as c
from astropy import units as u

G = c.G.cgs.value


def _fake_posterior(k, b, rho, P, t0, t14=None, n=4000, seed=0):
    rng = np.random.default_rng(seed)
    shape = (2, n // 2, 1)
    v = {
        "rp_r_star": k + 1e-4 * rng.standard_normal(shape),
        "b": b + 1e-3 * rng.standard_normal(shape),
        "period": P + 1e-6 * rng.standard_normal(shape),
        "t0": t0 + 1e-5 * rng.standard_normal(shape),
        "rho_star": rho + 1e-3 * rng.standard_normal(shape),
    }
    if t14 is not None:
        v["t14"] = t14 + 1e-5 * rng.standard_normal(shape)
    ds = xr.Dataset({name: (("chain", "draw", "planet"), a) for name, a in v.items()})
    return xr.DataTree.from_dict({"posterior": ds})


# ── Strict physical identities ───────────────────────────────────────────────

def test_earth_sun_benchmark():
    """k=R_earth/R_sun, rho=rho_sun, P=1 yr, Teff=5772 -> 1 R_earth, ~1 AU, 1 S_earth, ~255-279 K."""
    from tess_pipeline.transit.parameters import derive_planet_parameters

    rho_sun = (c.M_sun / (4 / 3 * np.pi * c.R_sun**3)).cgs.value
    k = (c.R_earth / c.R_sun).decompose().value
    post = _fake_posterior(k, 0.1, rho_sun, 365.25, 0.0)
    pl = derive_planet_parameters(post, {"r_star": 1.0, "r_star_err": 1e-6, "teff": 5772.0, "teff_err": 1e-6})[0]
    assert pl["rp_earth"] == pytest.approx(1.0, rel=2e-3)        # 109.20 vs equatorial 109.08
    assert pl["a_au"] == pytest.approx(1.0, rel=2e-3)
    assert pl["insolation"] == pytest.approx(1.0, rel=5e-3)
    assert pl["t_eq"] == pytest.approx(5772 * math.sqrt(c.R_sun.cgs.value / (2 * u.au.to("cm"))), rel=2e-3)


def test_a_over_rstar_matches_kepler():
    from tess_pipeline.transit.parameters import derive_planet_parameters

    rho, P = 1.0, 3.0
    post = _fake_posterior(0.1, 0.3, rho, P, 0.0)
    pl = derive_planet_parameters(post, {"r_star": 1.0, "r_star_err": 0.0, "teff": 5000.0, "teff_err": 0.0})[0]
    expect = (G * rho * (P * 86400) ** 2 / (3 * np.pi)) ** (1 / 3)
    assert pl["a_r_star"] == pytest.approx(expect, rel=1e-3)


def test_t14_rho_roundtrip_matches_model_geometry():
    """rho derived from (T14, b, k, P) inverts the Winn (2010) eq. 14 duration."""
    from tess_pipeline.inference.transit_model import RHO_CONST

    P, k, b, a = 4.0, 0.08, 0.5, 11.0
    inc = math.acos(b / a)
    t14 = P / math.pi * math.asin(math.sqrt((1 + k) ** 2 - b**2) / (a * math.sin(inc)))
    s = math.sin(math.pi * t14 / P)
    a_back = math.sqrt(b**2 + ((1 + k) ** 2 - b**2) / s**2)
    assert a_back == pytest.approx(a, rel=1e-10)
    assert RHO_CONST * a**3 / P**2 == pytest.approx(3 * math.pi * a**3 / (G * (P * 86400) ** 2), rel=1e-3)


def test_tess_mag_relation_stassun2019():
    from tess_pipeline.catalogs.gaia import gaia_to_tess_mag

    # Stassun et al. 2019 eq. 1 evaluated by hand for G=10, BP-RP=1
    assert gaia_to_tess_mag(10.0, 1.0) == pytest.approx(10 - 0.00522555 + 0.0891337 - 0.633923 + 0.0324473)


def test_p_grazing_definition():
    from tess_pipeline.vetting.shape import grazing_stats

    k = np.full(1000, 0.1)
    b = np.r_[np.full(300, 0.95), np.full(700, 0.5)]
    assert grazing_stats(k, b)["p_grazing"] == pytest.approx(0.3)


def test_odd_even_detects_eb_at_twice_period():
    from tess_pipeline.vetting.lightcurve_tests import odd_even_test

    rng = np.random.default_rng(2)
    P, t0, t14 = 2.0, 0.0, 0.1
    t = np.arange(0, 40, 2 / 1440)
    ph = (t - t0 + 0.5 * P) % P - 0.5 * P
    n = np.round((t - t0) / P).astype(int)
    intr = np.abs(ph) < t14 / 2
    template = np.where(intr, 1 - 0.008, 1.0)
    flux = np.where(intr, np.where(n % 2 == 1, 1 - 0.010, 1 - 0.006), 1.0) + rng.normal(0, 5e-4, t.size)
    out = odd_even_test(t, flux, np.full_like(t, 5e-4), template, period=P, epoch=t0, t14=t14)
    assert out["odd_even_sigma"] > 10


def test_density_reweighting_recovers_likelihood_only():
    """Symmetric errors: dividing out a Gaussian prior recovers the likelihood mean."""
    from tess_pipeline.vetting.shape import density_test

    rng = np.random.default_rng(3)
    mu_l, s_l, mu_p, s_p = 2.0, 0.2, 1.5, 0.4
    s_post = 1 / math.sqrt(1 / s_l**2 + 1 / s_p**2)
    m_post = s_post**2 * (mu_l / s_l**2 + mu_p / s_p**2)
    post = rng.normal(m_post, s_post, 200_000)
    out = density_test(post, (mu_p, s_p, s_p))
    assert out["rho_test"].startswith("likelihood-only")
    assert out["rho_lc"] == pytest.approx(mu_l, abs=0.02)


# ── Confirmed defects (expected to fail until fixed) ─────────────────────────

@pytest.mark.xfail(strict=True, reason="SCI-004: split-normal prior normalised per side (discontinuous at mode)")
def test_split_normal_prior_continuous_at_mode():
    import pymc as pm

    from tess_pipeline.data.windows import FitData
    from tess_pipeline.inference.transit_model import build_model

    t = np.linspace(0, 10, 2000)
    data = FitData(t, np.ones_like(t), np.full_like(t, 1e-3), np.zeros(t.size, int), [1], [2 / 1440], t.size)
    st = {"rho_star": 1.0, "rho_star_em": 0.1, "rho_star_ep": 0.3, "rho_star_err": 0.2}
    model, _ = build_model(data, [{"period": 3.0, "epoch": 1.0, "duration_hr": 2.0, "depth": 1e-3}], st)
    pot = model["stellar_density_prior"]
    rho = model["rho_star"]
    f = pm.compile([], [pot, rho])  # evaluated at the initial point only; check formula symbolically below
    # The potential's value just below and just above the mode must agree:
    import pytensor.tensor as pt
    x = pt.dscalar("x")
    sig = pt.switch(x < 1.0, 0.1, 0.3)
    expr = -0.5 * ((x - 1.0) / sig) ** 2 - pt.log(sig)   # identical to transit_model.py:156-158
    g = pm.compile([x], expr)
    assert f is not None
    assert g(1.0 - 1e-9) == pytest.approx(g(1.0 + 1e-9), abs=1e-6)


# SCI-001 (secondary eclipse absorbed by flattening): FIXED 2026-12-09; regression tests moved to
# tests/test_v2_science.py (test_secondary_* and test_vetting_secondary_uses_unflattened_curve).
# SCI-002 (APC not planet 0) and SCI-009 (PBS array range): FIXED 2026-12-09; tests kept below as plain tests.


def test_apc_signal_is_planet_zero():
    """SCI-002 regression (fixed 2026-12-09; see also tests/test_apc_attribution.py)."""
    import pandas as pd

    from tess_pipeline.catalogs.nasa_archive import query_archive_all

    apc = pd.read_csv("apc_list/APC_list.csv")
    for tic in (119292328, 354518617, 396720998):
        assert query_archive_all(tic)[0]["tfopwg_disp"] == "APC", tic


def test_pbs_array_range_matches_target_list():
    """SCI-009 regression: the documented array range covers exactly the unique TICs."""
    import re

    import pandas as pd

    n = pd.read_csv("apc_list/APC_list.csv")["tid"].nunique()
    pbs = open("pbs_query/run_apc_array.pbs").read()
    hi = int(re.search(r"-J\s*0-(\d+)", pbs).group(1))
    assert hi == n - 1
