"""
data/windows.py — Build the dataset for the transit + GP fit.

The v2 model fits **un-flattened** PDCSAP flux, sector by sector, but only in
windows around the predicted transits of every signal:

    |t − t_n| < max(window_t14 · T14, window_min_days)

Far from transit the data carry no information about the planet; they only
cost GP evaluations and memory (v1 fitted up to 2×10⁵ cadences and failed
out of memory). The windows are wide enough (default ±3 T14, ≥ 0.3 d) for the
GP to learn the local variability on either side of each event, and the
secondary-eclipse phase can be added for vetting.

Each sector is normalised by the median of its out-of-transit flux and gets
its own index, so the model can fit per-sector offsets and jitter. Upward
outliers (flares, cosmic rays) are clipped; downward points are never clipped.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np

from tess_pipeline.utils.logging import get_logger

log = get_logger(__name__)


@dataclass
class FitData:
    time: np.ndarray            # BTJD, sorted
    flux: np.ndarray            # relative flux (normalised to 1 per sector)
    flux_err: np.ndarray
    sector_index: np.ndarray    # 0..n_sectors-1 for each cadence
    sectors: list[int]          # sector number for each index
    texp: list[float]           # exposure time (d) for each sector index
    n_total: int = 0            # cadences before windowing
    windows: list[tuple[float, float]] = field(default_factory=list)

    @property
    def n_sectors(self) -> int:
        return len(self.sectors)

    def __len__(self) -> int:
        return len(self.time)

    def subset(self, mask: np.ndarray) -> "FitData":
        return FitData(self.time[mask], self.flux[mask], self.flux_err[mask],
                       self.sector_index[mask], self.sectors, self.texp, self.n_total, self.windows)


def predicted_transits(period: float, epoch: float, t_min: float, t_max: float) -> np.ndarray:
    n0 = np.ceil((t_min - epoch) / period)
    n1 = np.floor((t_max - epoch) / period)
    return epoch + period * np.arange(n0, n1 + 1)


def in_transit_mask(t: np.ndarray, ephemerides: list[dict[str, Any]], *, scale: float = 1.0) -> np.ndarray:
    """True within ±scale·T14/2 of any transit."""
    m = np.zeros(len(t), dtype=bool)
    for e in ephemerides:
        P, t0 = e["period"], e["epoch"]
        half = 0.5 * scale * (e.get("duration_hr") or 3.0) / 24.0
        ph = (t - t0 + 0.5 * P) % P - 0.5 * P
        m |= np.abs(ph) < half
    return m


def window_mask(t: np.ndarray, ephemerides: list[dict[str, Any]], *, window_t14: float,
                window_min_days: float, include_secondary: bool = False) -> np.ndarray:
    m = np.zeros(len(t), dtype=bool)
    for e in ephemerides:
        P, t0 = e["period"], e["epoch"]
        t14 = (e.get("duration_hr") or 3.0) / 24.0
        half = max(window_t14 * t14, window_min_days)
        half = min(half, 0.45 * P)  # never let windows of one planet merge into a full orbit
        ph = (t - t0 + 0.5 * P) % P - 0.5 * P
        m |= np.abs(ph) < half
        if include_secondary:
            m |= np.abs(np.abs(ph) - 0.5 * P) < half
    return m


def _robust_std(x: np.ndarray) -> float:
    med = np.median(x)
    return 1.4826 * np.median(np.abs(x - med))


def _sector_of(lc: Any, default: int) -> int:
    for k in ("SECTOR", "sector"):
        try:
            v = lc.meta.get(k)
            if v is not None:
                return int(v)
        except Exception:  # noqa: BLE001
            pass
    return default


def _texp_days(lc: Any, t: np.ndarray) -> float:
    try:
        v = lc.meta.get("TIMEDEL")
        if v:
            return float(v)
    except Exception:  # noqa: BLE001
        pass
    return float(np.median(np.diff(t))) if len(t) > 1 else 2.0 / 1440.0


def build_fit_data(
    collection: Any,
    ephemerides: list[dict[str, Any]],
    *,
    window_t14: float = 3.0,
    window_min_days: float = 0.3,
    sigma_upper: float = 5.0,
    include_secondary: bool = False,
    exclude_ephemerides: list[dict[str, Any]] | None = None,
    exclude_scale: float = 2.0,
) -> FitData:
    """Assemble windowed, per-sector-normalised PDCSAP data for the fit.

    Cadences within ±exclude_scale·T14/2 of a transit in ``exclude_ephemerides`` (signals that
    are deliberately not modelled, e.g. TFOPWG false positives) are removed.
    """
    if not ephemerides:
        raise ValueError("At least one ephemeris is required to build fit windows")

    times, fluxes, errs, idx, sectors, texps = [], [], [], [], [], []
    n_total = 0
    for i, lc in enumerate(collection):
        t = np.asarray(lc.time.value, dtype=float)
        f = np.asarray(lc.flux.value, dtype=float)
        e = np.asarray(lc.flux_err.value, dtype=float) if lc.flux_err is not None else np.full_like(f, np.nan)
        good = np.isfinite(t) & np.isfinite(f) & np.isfinite(e) & (e > 0)
        t, f, e = t[good], f[good], e[good]
        if len(t) < 10:
            continue
        n_total += len(t)

        oot = ~in_transit_mask(t, ephemerides, scale=1.5)
        norm = np.median(f[oot]) if oot.sum() > 10 else np.median(f)
        f, e = f / norm, e / norm

        # clip upward outliers only, against a running median of out-of-transit flux
        resid = f - 1.0
        scale = _robust_std(resid[oot]) if oot.sum() > 10 else _robust_std(resid)
        keep = resid < sigma_upper * max(scale, 1e-6)
        t, f, e = t[keep], f[keep], e[keep]

        w = window_mask(t, ephemerides, window_t14=window_t14, window_min_days=window_min_days,
                        include_secondary=include_secondary)
        if exclude_ephemerides:
            w &= ~in_transit_mask(t, exclude_ephemerides, scale=exclude_scale)
        if not w.any():
            continue
        sec = _sector_of(lc, i)
        k = len(sectors)
        sectors.append(sec)
        texps.append(_texp_days(lc, np.asarray(lc.time.value, dtype=float)))
        times.append(t[w]); fluxes.append(f[w]); errs.append(e[w]); idx.append(np.full(w.sum(), k))

    if not times:
        raise ValueError("No cadences fall inside any transit window; check the ephemeris (BTJD?)")

    t = np.concatenate(times)
    order = np.argsort(t, kind="mergesort")
    t = t[order]
    uniq = np.concatenate([[True], np.diff(t) > 0])
    data = FitData(
        time=t[uniq],
        flux=np.concatenate(fluxes)[order][uniq],
        flux_err=np.concatenate(errs)[order][uniq],
        sector_index=np.concatenate(idx)[order][uniq].astype(int),
        sectors=sectors,
        texp=texps,
        n_total=n_total,
    )
    log.info("Fit data: %d of %d cadences in transit windows (%.1f per cent), %d sector(s)",
             len(data), n_total, 100.0 * len(data) / max(n_total, 1), data.n_sectors)
    return data
