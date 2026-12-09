"""Unit tests for the v2 science changes (no network, no sampling)."""

from __future__ import annotations

import math
from types import SimpleNamespace

import numpy as np
import pytest

from tess_pipeline.catalogs.gaia import gaia_to_tess_mag, select_target
from tess_pipeline.utils.timeconv import assert_epoch_consistent, shift_epoch_near, to_btjd
from tess_pipeline.vetting import gaia_checks, lightcurve_tests, shape
from tess_pipeline.vetting.disposition import classify


# ── time systems ────────────────────────────────────────────────────────────

def test_to_btjd_converts_bjd_and_keeps_btjd():
    assert to_btjd(2459360.160536) == pytest.approx(2360.160536)
    assert to_btjd(2360.16) == 2360.16
    assert to_btjd(None) is None
    assert to_btjd(float("nan")) is None


def test_shift_epoch_keeps_ephemeris():
    t0 = shift_epoch_near(1000.0, 3.0, 1500.4)
    assert abs(t0 - 1500.4) <= 1.5
    assert ((t0 - 1000.0) / 3.0) == pytest.approx(round((t0 - 1000.0) / 3.0))


def test_epoch_consistency_rejects_bjd_against_btjd_data():
    with pytest.raises(ValueError):
        assert_epoch_consistent(2459360.16, 3300.0, 3330.0)
    assert_epoch_consistent(3310.0, 3300.0, 3330.0)


# ── Gaia ────────────────────────────────────────────────────────────────────

def test_tess_mag_relation_solar_colour():
    # Stassun et al. (2019): T ≈ G − 0.42 for BP−RP ≈ 0.8
    assert gaia_to_tess_mag(10.0, 0.8) == pytest.approx(9.58, abs=0.02)
    assert gaia_to_tess_mag(10.0, None) == pytest.approx(9.57)
    assert gaia_to_tess_mag(None, 0.8) is None


def test_select_target_prefers_magnitude_match_over_proximity():
    rows = [
        {"source_id": "near_faint", "sep_arcsec": 0.4, "phot_g_mean_mag": 15.0, "bp_rp": 1.0},
        {"source_id": "target", "sep_arcsec": 1.8, "phot_g_mean_mag": 10.0, "bp_rp": 0.8},
    ]
    assert select_target(rows, tmag=9.6)["source_id"] == "target"
    assert select_target(rows, tmag=None)["source_id"] == "near_faint"
    assert select_target([{"source_id": "x", "sep_arcsec": 9.0}], tmag=10) is None


def test_blend_check_required_depth():
    gaia = {"tmag_gaia": 10.0, "neighbours": [
        {"source_id": "a", "sep_arcsec": 30.0, "tmag_gaia": 12.5},   # 10x fainter
        {"source_id": "b", "sep_arcsec": 30.0, "tmag_gaia": 17.5},   # 1000x fainter
        {"source_id": "c", "sep_arcsec": 90.0, "tmag_gaia": 10.5},   # outside 2 px
    ]}
    res = gaia_checks.blend_check(gaia, depth_ppm=5000.0)
    assert res["n_neighbours"] == 2
    assert res["n_viable_blends"] == 1          # 'a' needs a 5 per cent eclipse; 'b' would need 500 per cent
    assert res["viable_blends"][0]["required_depth"] == pytest.approx(0.05, rel=1e-3)


def test_host_binarity_flags():
    assert gaia_checks.host_binarity({"ruwe": 1.0})["host_binarity"] is False
    r = gaia_checks.host_binarity({"ruwe": 2.3, "non_single_star": 1})
    assert r["host_binarity"] and len(r["host_binarity_reasons"]) == 2


# ── light-curve vetting ─────────────────────────────────────────────────────

def _box_lc(depth_odd, depth_even, P=2.0, t0=0.5, dur=0.1, n_days=40, noise=2e-4, seed=0):
    rng = np.random.default_rng(seed)
    t = np.arange(0, n_days, 2 / 1440)
    phase = (t - t0 + 0.5 * P) % P - 0.5 * P
    n = np.round((t - t0) / P).astype(int)
    intr = np.abs(phase) < dur / 2
    template = np.where(intr, 1 - 1.0e-2, 1.0)
    depth = np.where(np.mod(n, 2) == 1, depth_odd, depth_even)
    flux = 1 - np.where(intr, depth, 0) + rng.normal(0, noise, t.size)
    return t, flux, np.full(t.size, noise), template


def test_odd_even_detects_eb_at_twice_period():
    t, f, e, tpl = _box_lc(0.010, 0.006)
    res = lightcurve_tests.odd_even_test(t, f, e, tpl, period=2.0, epoch=0.5, t14=0.1)
    assert res["odd_even_sigma"] > 10


def test_odd_even_quiet_for_planet():
    t, f, e, tpl = _box_lc(0.010, 0.010)
    res = lightcurve_tests.odd_even_test(t, f, e, tpl, period=2.0, epoch=0.5, t14=0.1)
    assert res["odd_even_sigma"] < 3


def test_secondary_eclipse_recovered():
    rng = np.random.default_rng(1)
    t = np.arange(0, 40, 2 / 1440)
    P, t0, dur = 2.0, 0.5, 0.1
    ph = ((t - t0) / P) % 1.0
    f = 1 + rng.normal(0, 3e-4, t.size)
    f[np.abs(ph - 0.5) < 0.5 * dur / P] -= 1500e-6
    res = lightcurve_tests.secondary_eclipse_test(t, f, None, period=P, epoch=t0, t14=dur)
    assert res["depth_ppm_phase05"] == pytest.approx(1500, abs=150)
    assert res["phase_max_snr"] == pytest.approx(0.5, abs=0.02)


def _variable_eb_lc(sec_ppm, p_rot, amp, seed, P=3.7, t0=1501.3, t14_hr=3.0):
    rng = np.random.default_rng(seed)
    t = np.arange(1500.0, 1527.0, 2 / 1440)
    ph = (t - t0 + 0.5 * P) % P - 0.5 * P
    f = 1 + amp * np.sin(2 * np.pi * t / p_rot + seed) + rng.normal(0, 3e-4, t.size)
    f[np.abs(ph) < t14_hr / 48] -= 0.01
    f[np.abs(np.abs(ph) - 0.5 * P) < t14_hr / 48] -= sec_ppm * 1e-6
    return t, f, np.full_like(t, 3e-4), P, t0, t14_hr / 24


@pytest.mark.parametrize("p_rot, amp", [(5.0, 0.005), (1.2, 0.002)])
def test_secondary_recovered_in_unflattened_variable_star(p_rot, amp):
    """SCI-001 regression: the local fit recovers an eclipse that SG flattening removed 45-71 % of."""
    t, f, e, P, t0, t14 = _variable_eb_lc(2000, p_rot, amp, seed=0)
    res = lightcurve_tests.secondary_eclipse_test(t, f, e, period=P, epoch=t0, t14=t14)
    assert res["method"] == "local"
    assert res["depth_ppm_phase05"] == pytest.approx(2000, rel=0.05)
    assert res["phase_max_snr"] == pytest.approx(0.5, abs=0.02)


@pytest.mark.parametrize("p_rot, amp", [(1.2, 0.002), (0.6, 0.002), (3.7, 0.003)])
def test_secondary_no_false_detection_under_variability(p_rot, amp):
    """SCI-001 regression: no spurious occultation from stellar variability (incl. P_rot = P_orb)."""
    for seed in range(3):
        t, f, e, P, t0, t14 = _variable_eb_lc(0, p_rot, amp, seed=seed)
        res = lightcurve_tests.secondary_eclipse_test(t, f, e, period=P, epoch=t0, t14=t14)
        assert abs(res["snr_phase05"]) < 3


def test_vetting_secondary_uses_unflattened_curve():
    """SCI-001 regression: run_vetting feeds lightcurve_raw, not the flattened curve, to the test."""
    from tess_pipeline.vetting import run_vetting

    t, f, e, P, t0, t14 = _variable_eb_lc(2000, 1.2, 0.002, seed=1)
    raw = SimpleNamespace(time=SimpleNamespace(value=t), flux=SimpleNamespace(value=f),
                          flux_err=SimpleNamespace(value=e))
    flat = SimpleNamespace(time=SimpleNamespace(value=t), flux=SimpleNamespace(value=np.ones_like(f)),
                           flux_err=SimpleNamespace(value=e))
    results = SimpleNamespace(
        model={}, stellar={"teff": 5000.0}, gaia={}, metadata={"detections": []},
        planets=[{"period": P, "t0": t0, "t14_hr": 24 * t14, "rp_r_star": 0.1, "a_r_star": 10.0}],
        diagnostics={"converged": True}, posterior={"posterior": {}}, lightcurve=flat, lightcurve_raw=raw)
    v = run_vetting(results)["planets"][0]
    assert v["secondary"]["input"] == "pdcsap_unflattened"
    assert v["secondary"]["depth_ppm_phase05"] == pytest.approx(2000, rel=0.05)
    assert v["disposition"] == "EB-LIKE"


def test_planet_occultation_bound_hot_jupiter():
    d = lightcurve_tests.max_planet_occultation_ppm(0.1, 5.0, 6000.0)
    assert 100 < d < 1000
    assert lightcurve_tests.max_planet_occultation_ppm(0.1, None, 6000.0) is None


# ── posterior shape ─────────────────────────────────────────────────────────

def test_grazing_probability_and_full_radius():
    rng = np.random.default_rng(2)
    k = np.full(4000, 0.1)
    b = np.concatenate([rng.uniform(0, 0.5, 2000), rng.uniform(0.95, 1.05, 2000)])
    r = np.full(4000, 1.0)
    g = shape.grazing_stats(k, b, r)
    assert g["p_grazing"] == pytest.approx(0.5, abs=0.02)
    assert g["rp_earth_full"] == pytest.approx(10.92, rel=1e-3)


def test_density_test_removes_prior_pull():
    # light-curve density centred at 0.5 with σ = 0.05; prior at 1.0 ± 0.5 (weak)
    rng = np.random.default_rng(3)
    lc = rng.normal(0.5, 0.05, 200_000)
    prior_w = np.exp(-0.5 * ((lc - 1.0) / 0.5) ** 2)
    post = rng.choice(lc, 20_000, p=prior_w / prior_w.sum())
    res = shape.density_test(post, (1.0, 0.5, 0.5))
    assert res["rho_test"].startswith("likelihood-only")
    assert res["rho_lc"] == pytest.approx(0.5, abs=0.01)
    assert res["z_rho"] < -0.9


# ── disposition rules ───────────────────────────────────────────────────────

def test_disposition_precedence():
    base = {"stellar_quality": "catalog", "p_grazing": 0.05, "rp_earth": 12.0}
    assert classify(base, converged=True)["disposition"] == "PLANET-LIKE"
    assert classify({**base, "odd_even_sigma": 5}, converged=True)["disposition"] == "EB-LIKE"
    assert classify({**base, "p_grazing": 0.9}, converged=True)["disposition"] == "V-SHAPED"
    assert classify({**base, "rp_earth": 40.0}, converged=True)["disposition"] == "EB-LIKE"
    assert classify(base, converged=False)["disposition"] == "UNDETERMINED"
    blend = {**base, "blend": {"n_plausible_blends": 1}}
    assert classify(blend, converged=True)["disposition"] == "BLEND-POSSIBLE"
    flags = classify({**base, "z_rho": -5, "stellar_quality": "partial"}, converged=True)["flags"]
    assert "density_tension" in flags and "stellar_params_provisional" in flags


# ── stellar parameters: nothing invented ────────────────────────────────────

def test_stellar_merge_never_invents_mass(monkeypatch):
    from tess_pipeline.catalogs import stellar

    tic = {"teff": 6100.0, "teff_err": 120.0, "r_star": 1.28, "r_star_err": None,
           "m_star": None, "m_star_err": None, "logg": 4.3, "logg_err": 0.1}
    out = stellar.characterize_star({"tic_id": 1, "ra": 10.0, "dec": -5.0}, method="catalog",
                                    tic_params=tic, simbad_params={})
    assert out["m_star"] is None and out["rho_star"] is None
    assert out["stellar_quality"] == "partial"
    assert "Torres" not in str(out)


def test_stellar_uses_gaia_flame_when_tic_lacks_errors():
    from tess_pipeline.catalogs import stellar

    tic = {"teff": 5800.0, "teff_err": 100.0, "r_star": 1.0, "r_star_err": None,
           "m_star": 1.0, "m_star_err": 0.1}
    gaia = {"tic_id": 1, "ra": 0.0, "dec": 0.0, "r_star": 1.05, "r_star_err": 0.03}
    out = stellar.characterize_star(gaia, method="catalog", tic_params=tic, simbad_params={})
    assert out["r_star"] == pytest.approx(1.05)
    assert out["r_star_source"] == "Gaia DR3"
    assert out["stellar_quality"] == "catalog"
    assert out["rho_star"] == pytest.approx(1.40984 / 1.05**3, rel=1e-4)


# ── isochrone wrapper ───────────────────────────────────────────────────────

def test_isochrone_unavailable_without_grid(tmp_path, monkeypatch):
    from tess_pipeline.catalogs import isochrone

    monkeypatch.setenv("ISOCLASSIFY", str(tmp_path))
    ok, reason = isochrone.isochrone_available()
    assert not ok and "grid" in reason or "isoclassify" in reason
    assert isochrone.fit_isochrone({}, {}, {}) is None


@pytest.mark.parametrize("rho_reported, factor", [(1.0, 1.40984), (1.40984, 1.0)])
def test_isochrone_density_units_detected(rho_reported, factor):
    from tess_pipeline.catalogs.isochrone import parse_result

    res = SimpleNamespace(rad=1.0, radep=0.02, radem=0.02, mass=1.0, massep=0.05, massem=0.05,
                          rho=rho_reported, rhoep=0.05, rhoem=0.05, teff=5772, teffep=50, teffem=50,
                          logg=4.44, loggep=0.02, loggem=0.02, lum=1.0, lumep=0.05, lumem=0.05,
                          age=4.5, ageep=1, ageem=1, feh=0.0, fehep=0.1, fehem=0.1)
    out = parse_result(res, dust="none", band="kmag")
    assert out["rho_star"] == pytest.approx(rho_reported * factor, rel=1e-6)


# ── fit windows ─────────────────────────────────────────────────────────────

def test_window_mask_and_fit_data():
    lk = pytest.importorskip("lightkurve")
    from tess_pipeline.data.windows import build_fit_data

    t = np.arange(2000.0, 2027.0, 2 / 1440)
    f = np.full(t.size, 500.0) + np.random.default_rng(0).normal(0, 0.2, t.size)
    f[100] = 900.0  # flare
    lc = lk.LightCurve(time=t, flux=f, flux_err=np.full(t.size, 0.2))
    lc.meta["SECTOR"] = 40
    eph = [{"period": 3.0, "epoch": 2001.5, "duration_hr": 2.4}]
    d = build_fit_data([lc], eph, window_t14=3.0, window_min_days=0.3)
    assert d.sectors == [40]
    assert np.allclose(np.median(d.flux), 1.0, atol=1e-3)
    assert d.flux.max() < 1.01          # flare clipped
    # every kept cadence within max(3*T14, 0.3 d) of a transit
    ph = (d.time - 2001.5 + 1.5) % 3.0 - 1.5
    assert np.all(np.abs(ph) < 0.3 + 1e-9)
    assert len(d) < 0.25 * d.n_total


def test_gaia_source_id_kept_exact():
    from astropy.table import Table

    from tess_pipeline.catalogs.gaia import _half_range, _rows

    t = Table({"SOURCE_ID": np.array([1680911012650126848], dtype=np.int64), "ra": [1.0]})
    assert _rows(t)[0]["source_id"] == "1680911012650126848"
    # one-sided FLAME bound falls back to |value - bound|
    assert _half_range(None, 0.75, 0.775) == pytest.approx(0.025)
    assert _half_range(0.80, 0.75) == pytest.approx(0.025)
