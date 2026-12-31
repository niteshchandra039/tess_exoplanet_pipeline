"""Regression tests for the two failures in the Dec 2026 timing pilot.

1. Concurrent downloads shared ``data/fits/mastDownload`` and one process
   deleted it while others were still writing (TOI-326, 153, 800 failed).
2. The HTML report crashed formatting ``sde=None`` for a catalogue-ephemeris
   detection (TOI-224).
"""
from __future__ import annotations

from pathlib import Path

import pytest

import tess_pipeline.data.download as dl
from tess_pipeline.exceptions import DataDownloadError


class _Row:
    def __init__(self, search, sec):
        self.search, self.sec = search, sec

    def download(self, *, flux_column, download_dir, quality_bitmask):
        s = self.search
        s.calls.append(self.sec)
        d = Path(download_dir) / "mastDownload" / "TESS" / f"s{self.sec}"
        d.mkdir(parents=True, exist_ok=True)
        f = d / f"tess-s{self.sec:04d}-{s.tic:016d}-0000-s_lc.fits"
        f.write_bytes(b"partial")
        if s.fail.get(self.sec, 0) > 0:
            s.fail[self.sec] -= 1
            raise RuntimeError("MAST returns ERROR: File was not downloaded")
        return object()


class _FakeSearch:
    def __init__(self, tic, sectors, fail=None):
        self.tic, self.sectors, self.fail, self.calls = tic, sectors, dict(fail or {}), []

    def __len__(self):
        return len(self.sectors)

    def __getitem__(self, idx):
        return _Row(self, self.sectors[idx])


@pytest.fixture(autouse=True)
def _no_sleep(monkeypatch):
    monkeypatch.setattr(dl.time, "sleep", lambda s: None)


def _rows(search):
    return [(sec, i) for i, sec in enumerate(search.sectors)]


def test_sectors_land_flat_and_staging_is_private(tmp_path):
    # Another process's in-flight download must survive our cleanup.
    other = tmp_path / "mastDownload" / "TESS" / "other.fits"
    other.parent.mkdir(parents=True)
    other.write_bytes(b"x")
    s = _FakeSearch(42, [1, 2, 3])
    dl._download_rows(s, _rows(s), tmp_path, 42, "default")
    assert sorted(p.name for p in tmp_path.glob("*.fits")) == [
        f"tess-s{k:04d}-{42:016d}-0000-s_lc.fits" for k in (1, 2, 3)
    ]
    assert other.exists()
    assert not list(tmp_path.glob(".staging-*"))


def test_transient_failure_retries_only_that_sector(tmp_path):
    s = _FakeSearch(42, [1, 2, 3], fail={2: 2})
    dl._download_rows(s, _rows(s), tmp_path, 42, "default")
    assert s.calls == [1, 2, 2, 2, 3]
    assert len(list(tmp_path.glob("*.fits"))) == 3


def test_persistent_failure_keeps_finished_sectors(tmp_path):
    s = _FakeSearch(42, [1, 2, 3], fail={2: 99})
    with pytest.raises(DataDownloadError, match="sector 2 .*1/3"):
        dl._download_rows(s, _rows(s), tmp_path, 42, "default")
    names = [p.name for p in tmp_path.glob("*.fits")]
    assert names == [f"tess-s0001-{42:016d}-0000-s_lc.fits"]  # no partial sector 2
    assert s.calls.count(2) == dl.DOWNLOAD_ATTEMPTS
    assert not list(tmp_path.glob(".staging-*"))


def test_rerun_fetches_only_missing_sectors(tmp_path, monkeypatch):
    import lightkurve as lk
    from astropy.table import Table

    tic = 42
    (tmp_path / f"tess-s0001-{tic:016d}-0000-s_lc.fits").write_bytes(b"x")
    s = _FakeSearch(tic, [1, 2])
    s.table = Table({"sequence_number": [1, 2]})
    monkeypatch.setattr(lk, "search_lightcurve", lambda *a, **k: s)
    monkeypatch.setenv("TESS_PIPELINE_FITS_DIR", str(tmp_path))
    loaded = {}
    monkeypatch.setattr(
        dl, "load_lightcurves_from_fits",
        lambda files, **k: loaded.setdefault("files", sorted(Path(f).name for f in files)) or [1],
    )
    dl.download_lightcurves(tic, sectors="all")
    assert s.calls == [2]
    assert loaded["files"] == [f"tess-s{k:04d}-{tic:016d}-0000-s_lc.fits" for k in (1, 2)]


def test_detection_stat_handles_catalogue_ephemeris():
    from tess_pipeline.io.export import _detection_stat

    assert _detection_stat({"sde": None, "snr": None, "source": "toi-ephemeris"}) is None
    assert _detection_stat({"sde": None, "snr": 7.5}) == 7.5
    assert _detection_stat({"sde": 12.0, "snr": 7.5}) == 12.0
    assert _detection_stat({}) is None


def test_html_report_with_catalogue_ephemeris_detection(tmp_path):
    from tess_pipeline.io.export import _save_html_report
    from tess_pipeline.results import PipelineResults

    det = {"period": 705.58, "epoch": 1.0, "sde": None, "snr": None,
           "method": "catalogue", "source": "toi-ephemeris"}
    r = PipelineResults(
        target={"tic_id": 70797900, "name": "TOI-224"},
        detection=dict(det),
        planets=[{"period": 705.58}],
        metadata={"detections": [det, dict(det)]},
    )
    _save_html_report(r, tmp_path)
    assert "N/A" in (tmp_path / "report.html").read_text()
