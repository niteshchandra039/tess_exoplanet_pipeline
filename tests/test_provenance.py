"""SCI-013 / P0.4–P0.5: provenance in metadata, recorded priors, and batch-mode sampler progress logs."""

from __future__ import annotations

import hashlib
import json
import logging
from collections import namedtuple

import numpy as np
import pytest

from tess_pipeline.utils.provenance import file_fingerprint, git_state, package_versions, provenance


def test_file_fingerprint(tmp_path):
    f = tmp_path / "TOI_test.csv"
    f.write_bytes(b"tid,toi\n1,100.01\n")
    fp = file_fingerprint(f)
    assert fp["bytes"] == f.stat().st_size
    assert fp["sha256"] == hashlib.sha256(f.read_bytes()).hexdigest()
    assert file_fingerprint(tmp_path / "missing.csv") is None
    assert file_fingerprint(None) is None


def test_git_state_outside_repo(tmp_path):
    state = git_state(tmp_path / "x.py")
    assert state["commit"] is None


def test_provenance_is_json_serialisable():
    rec = provenance()
    json.dumps(rec)
    assert {"git", "python", "packages", "toi_table"} <= set(rec)
    assert rec["packages"]["numpy"] == np.__version__
    assert "not-a-real-package-xyz" not in package_versions(("numpy",))


Draw = namedtuple("Draw", ["chain", "is_last", "draw_idx", "tuning", "stats", "point"])


def test_sampler_progress_logs_and_counts_divergences(caplog):
    from tess_pipeline.inference.transit_model import SamplerProgress

    cb = SamplerProgress(chains=2, tune=10, draws=10, every=0.25)   # log every 5 draws
    with caplog.at_level(logging.INFO, logger="tess_pipeline"):
        for i in range(20):
            for c in (0, 1):
                div = (c == 1 and i >= 10 and i % 2 == 0)
                cb(trace=None, draw=Draw(c, i == 19, i, i < 10, [{"diverging": div}], {}))
    assert cb.counts == [20, 20]
    assert cb.divergences == [0, 5]            # divergences during tuning are not counted
    msgs = [r.getMessage() for r in caplog.records if "NUTS chain" in r.getMessage()]
    assert len(msgs) == 8                      # 4 per chain: 5, 10, 15, 20
    assert any("chain 1: 20/20 (draw), 5 divergences" in m for m in msgs)


def test_build_model_records_priors():
    pytest.importorskip("exoplanet")
    from tess_pipeline.data.windows import FitData
    from tess_pipeline.inference.transit_model import K_MAX, K_MIN, build_model

    t = np.arange(1500.0, 1503.0, 2 / 1440)
    data = FitData(t, np.ones_like(t), np.full_like(t, 1e-3), np.zeros(t.size, int), [1], [2 / 1440], t.size)
    _, info = build_model(data, [{"period": 2.7, "epoch": 1500.4, "duration_hr": 2.7, "depth": 0.01}],
                          {"rho_star": 1.4, "rho_star_err": 0.2})
    pri = info["priors"]
    json.dumps(pri)
    assert pri["log_ror"]["k_min"] == K_MIN and pri["log_ror"]["k_max"] == K_MAX
    assert pri["stellar_density"]["dist"] == "split-normal"
    assert {"period", "t0", "log_t14", "log_rho_gp", "log_sigma_gp"} <= set(pri)
    assert pri["log_t14"]["lower"] < pri["log_t14"]["upper"]
