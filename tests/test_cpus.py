"""available_cpus: env override, then the affinity mask, never the node total."""
import os

import pytest

from tess_pipeline.utils.cpus import available_cpus


def test_env_override(monkeypatch):
    monkeypatch.setenv("TESS_PIPELINE_THREADS", "4")
    assert available_cpus() == 4


@pytest.mark.parametrize("bad", ["", "0", "-2", "four"])
def test_bad_env_falls_back_to_affinity(monkeypatch, bad):
    monkeypatch.setenv("TESS_PIPELINE_THREADS", bad)
    monkeypatch.setattr(os, "sched_getaffinity", lambda pid: {0, 1, 2}, raising=False)
    monkeypatch.setattr(os, "cpu_count", lambda: 32)
    assert available_cpus() == 3


def test_no_affinity_uses_cpu_count(monkeypatch):
    monkeypatch.delenv("TESS_PIPELINE_THREADS", raising=False)
    monkeypatch.delattr(os, "sched_getaffinity", raising=False)
    monkeypatch.setattr(os, "cpu_count", lambda: 8)
    assert available_cpus() == 8


def test_tls_uses_available_cpus(monkeypatch):
    """run_tls passes available_cpus() to TLS when use_threads is not given."""
    import numpy as np
    import transitleastsquares
    from types import SimpleNamespace

    from tess_pipeline.transit import tls

    seen = {}

    class Stop(Exception):
        pass

    class FakeTLS:
        def __init__(self, *a, **k):
            pass

        def power(self, **kw):
            seen.update(kw)
            raise Stop

    monkeypatch.setattr(transitleastsquares, "transitleastsquares", FakeTLS)
    monkeypatch.setenv("TESS_PIPELINE_THREADS", "4")
    t = np.linspace(0, 27, 2000)
    q = SimpleNamespace(value=t)
    lc = SimpleNamespace(time=q, flux=SimpleNamespace(value=np.ones_like(t)), flux_err=None)
    from tess_pipeline.exceptions import PeriodSearchError

    with pytest.raises(PeriodSearchError):
        tls.run_tls(lc, period_min=0.5, period_max=10)
    assert seen["use_threads"] == 4
