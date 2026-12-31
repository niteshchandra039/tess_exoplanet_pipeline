"""SCI-002 regressions: the APC is planet 0 of the joint fit, and the results table attributes
each APC TOI to its own fitted signal (never blindly to index 0). No network, no sampling."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pandas as pd
import pytest

from tess_pipeline.catalogs import nasa_archive

ROOT = Path(__file__).resolve().parents[1]


def _rows(*recs):
    return [{"toi": t, "tid": "1", "tfopwg_disp": d, "pl_orbper": str(p), "pl_pnum": "1"} for t, d, p in recs]


def test_apc_ordered_before_confirmed_and_fp(monkeypatch):
    monkeypatch.setattr(nasa_archive, "_find_local_archive_csv", lambda: "fake.csv")
    monkeypatch.setattr(nasa_archive, "_load_local_archive_rows",
                        lambda _p: _rows(("100.01", "CP", 1.5), ("100.02", "FP", 7.0),
                                         ("100.03", "APC", 3.2), ("100.04", "PC", 9.1)))
    monkeypatch.setattr(nasa_archive, "_row_tic_id", lambda _r: 1)
    res = nasa_archive.query_archive_all(1)
    assert [r["toi"] for r in res] == ["100.03", "100.01", "100.04", "100.02"]


def test_real_archive_apc_first_on_every_host():
    if nasa_archive._find_local_archive_csv() is None:
        pytest.skip("no local TOI table")
    apc = pd.read_csv(ROOT / "apc_list" / "APC_list.csv")
    for tic in apc.tid.unique():
        res = nasa_archive.query_archive_all(int(tic))
        if res:
            assert res[0]["tfopwg_disp"] == "APC", tic


@pytest.fixture(scope="module")
def collect_mod():
    spec = importlib.util.spec_from_file_location("collect_results", ROOT / "scripts" / "collect_results.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _planet(P, rp):
    d = {"period": P, "rp_earth": rp}
    for k in ("rp_r_star", "b", "t0", "rho_star", "a_r_star", "t14_hr", "a_au", "t_eq"):
        d[k] = 1.0
    for k in list(d):
        d[k + "_16"], d[k + "_84"] = d[k] - 0.1, d[k] + 0.1
    return d


def _write_run(tmp_path, tic, planets, vet_tois=None, det_tois=None):
    d = tmp_path / f"TIC {tic}"
    d.mkdir()
    m = {"planets": planets, "stellar": {}, "diagnostics": {},
         "metadata": {"sectors_used": [1, 2],
                      "detections": [{"catalogue_toi": t, "depth": 1e-3} for t in (det_tois or [])]}}
    if vet_tois is not None:
        m["vetting"] = {"planets": [{"toi": t, "disposition": f"D{t}"} for t in vet_tois]}
    (d / f"TIC{tic}_metadata.json").write_text(json.dumps(m))


def test_collect_matches_apc_by_toi_not_index(collect_mod, tmp_path):
    # CP first in the fit (old ordering), APC second: the APC row must get planet 1
    _write_run(tmp_path, 119292328, [_planet(1.0, 11.0), _planet(2.0, 22.0)],
               vet_tois=["512.01", "512.02"], det_tois=["512.01", "512.02"])
    apc = pd.DataFrame({"toi": [512.02], "tid": [119292328], "st_tmag": [9.0], "pl_orbper": [2.0],
                        "pl_trandep": [1000.0], "pl_trandurh": [2.0], "pl_rade": [20.0]})
    apc.to_csv(tmp_path / "apc.csv", index=False)
    df = collect_mod.collect(tmp_path, tmp_path / "apc.csv", [])
    r = df.iloc[0]
    assert (r.toi, r.planet_index, r.toi_match, r.rp_earth, r.disposition) == ("512.02", 1, "vetting", 22.0, "D512.02")


def test_collect_two_apcs_on_one_host_give_two_rows(collect_mod, tmp_path):
    _write_run(tmp_path, 405425498, [_planet(3.0, 5.0), _planet(8.0, 9.0)], vet_tois=["2227.01", "2227.02"])
    apc = pd.DataFrame({"toi": [2227.01, 2227.02], "tid": [405425498] * 2, "st_tmag": [10.0] * 2,
                        "pl_orbper": [3.0, 8.0], "pl_trandep": [1e3] * 2, "pl_trandurh": [2.0] * 2,
                        "pl_rade": [5.0, 9.0]})
    apc.to_csv(tmp_path / "apc.csv", index=False)
    df = collect_mod.collect(tmp_path, tmp_path / "apc.csv", [])
    assert list(df.toi) == ["2227.01", "2227.02"] and list(df.rp_earth) == [5.0, 9.0]


def test_collect_v1_falls_back_to_period_and_flags_no_match(collect_mod, tmp_path):
    _write_run(tmp_path, 1, [_planet(1.0, 11.0), _planet(2.0, 22.0)])  # v1: no TOI stored anywhere
    _write_run(tmp_path, 2, [_planet(5.0, 3.0)])
    apc = pd.DataFrame({"toi": [1.01, 2.01], "tid": [1, 2], "st_tmag": [9.0, 9.0], "pl_orbper": [2.001, 9.0],
                        "pl_trandep": [1e3] * 2, "pl_trandurh": [2.0] * 2, "pl_rade": [1.0] * 2})
    apc.to_csv(tmp_path / "apc.csv", index=False)
    df = collect_mod.collect(tmp_path, tmp_path / "apc.csv", []).set_index("toi")
    assert (df.loc["1.01", "planet_index"], df.loc["1.01", "toi_match"]) == (1, "period")
    assert df.loc["2.01", "status"] == "apc_not_matched"


def test_classify_marks_invented_and_divergent_fits_unusable(collect_mod):
    """SCI-003 regression: fits with scaling-relation stellar inputs or divergences are never usable."""
    base = dict(status="ok", rhat_max=1.001, ess_min=2000, b=0.3, rp_r_star=0.1, rp_earth=10.0,
                rho_star=1.0, st_rho_star=1.0, st_rho_star_err=0.1, toi="1.01")
    df = pd.DataFrame([
        {**base, "divergences": 0, "st_r_star_source": "VizieR (TIC8.2)", "st_m_star_source": "VizieR (TIC8.2)"},
        {**base, "divergences": 0, "st_r_star_source": "VizieR (TIC8.2)", "st_m_star_source": "Torres et al. 2010"},
        {**base, "divergences": 0, "st_r_star_source": "Derived (Teff scaling)", "st_m_star_source": "Gaia FLAME"},
        {**base, "divergences": 13, "st_r_star_source": "VizieR (TIC8.2)", "st_m_star_source": "VizieR (TIC8.2)"},
    ])
    out = collect_mod.classify(df)
    assert list(out["class"]) == ["P"] * 4                     # morphology unchanged (v1 tables reproducible)
    assert list(out["usable"]) == [True, False, False, False]
    assert list(out["st_invented"]) == [False, True, True, False]
