"""
transit/detection.py — Period search orchestrator.

Two uses:

* **Refinement** of a known (TOI) ephemeris: TLS in a narrow window. The
  result refines P, T0, T14 and depth; its SDE is *not* a significance and no
  FAP or "confidence" is attached (v1 labelled these "Confirmed").
* **Blind search** for additional signals: iterative TLS on a 10-min *binned*
  light curve (v1 decimated it, discarding 80 per cent of the photons), over TLS's
  optimal frequency grid. A signal is accepted if its broad-search SDE meets
  ``sde_threshold`` (default 9; FAP ≈ 1e-4 for white noise, Hippke & Heller 2019).
  The best alias among P×{1/3, 1/2, 1, 2, 3} is chosen by TLS SNR on the
  unbinned light curve, which is comparable between windows.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from tess_pipeline.exceptions import PeriodSearchError
from tess_pipeline.utils.logging import get_logger

log = get_logger(__name__)

DEFAULT_SDE_THRESHOLD = 9.0
BIN_MINUTES = 10.0


def search_period(
    lc: Any,
    *,
    method: str = "tls",
    period_min: float = 0.5,
    period_max: float = 100.0,
    stellar: dict[str, Any] | None = None,
    is_archive: bool = False,
    **_ignored: Any,
) -> dict[str, Any]:
    """Run TLS and/or BLS once on *lc* and return the canonical detection dict."""
    tls_result = bls_result = None
    if method in ("tls", "both"):
        from tess_pipeline.transit.tls import run_tls

        tls_result = run_tls(lc, period_min=period_min, period_max=period_max, stellar=stellar)
    if method in ("bls", "both"):
        from tess_pipeline.transit.bls import run_bls

        bls_result = run_bls(lc, period_min=period_min, period_max=period_max)

    best_raw = tls_result if tls_result is not None else bls_result
    if best_raw is None:
        raise PeriodSearchError(f"No period search result available (method={method!r}).")
    det = _pack(best_raw, "tls" if tls_result is not None else "bls")
    det["source"] = "toi-refined" if is_archive else "search"

    if tls_result is not None and tls_result.get("_raw") is not None:
        raw = tls_result["_raw"]
        det["tls_result"] = raw
        det["tls_periods"] = list(getattr(raw, "periods", []))
        det["tls_power"] = list(getattr(raw, "power", []))
    if bls_result is not None and bls_result.get("_raw") is not None:
        raw = bls_result["_raw"]
        det["bls_result"] = raw
        det["bls_periods"] = list(getattr(raw, "period", []))
        det["bls_power"] = list(getattr(raw, "power", []))
    return det


def _pack(result: dict[str, Any], method: str) -> dict[str, Any]:
    return {
        "period": result["period"],
        "epoch": result.get("epoch"),
        "duration_hr": result.get("duration_hr"),
        "depth": result.get("depth"),
        "method": method,
        "sde": result.get("sde"),
        "snr": result.get("snr"),
        "fap": result.get("fap"),
        "odd_even_mismatch": result.get("odd_even_mismatch"),
        "transit_count": result.get("transit_count"),
        "search_window": result.get("search_window", "broad"),
    }


def bin_lightcurve(lc: Any, minutes: float = BIN_MINUTES) -> Any:
    """Average *lc* into bins of *minutes* (keeps all photons; errors combine)."""
    import astropy.units as u

    try:
        binned = lc.bin(time_bin_size=minutes * u.min)
        return binned.remove_nans()
    except Exception as exc:  # noqa: BLE001
        log.warning("Binning failed (%s); searching unbinned light curve", exc)
        return lc


def mask_transits(lc: Any, period: float, epoch: float, duration_hr: float | None,
                  *, width: float = 1.5) -> Any:
    """Remove cadences within ±width·T14/2 of every transit of a signal."""
    dur = (duration_hr or 3.0) / 24.0
    t = lc.time.value
    phase = (t - epoch + 0.5 * period) % period - 0.5 * period
    return lc[np.abs(phase) > 0.5 * width * dur]


def search_multiple_planets(
    lc: Any,
    *,
    method: str = "tls",
    period_min: float = 0.5,
    period_max: float = 100.0,
    stellar: dict[str, Any] | None = None,
    max_planets: int = 1,
    sde_threshold: float = DEFAULT_SDE_THRESHOLD,
    known: list[dict[str, Any]] | None = None,
    record: list[dict[str, Any]] | None = None,
) -> list[dict[str, Any]]:
    """Iteratively search, refine and mask signals in a flattened light curve.

    If *record* is a list, every broad-search spectrum is appended to it (including the last
    one, whose peak fell below the threshold), so the residual search can be plotted.

    A detection that duplicates a ``known`` signal or an earlier detection (same transits, or
    a period alias with coinciding transits; see :func:`is_duplicate_signal`) is not accepted:
    its transits are masked more widely and the search continues.
    """
    current = lc.copy()
    detections: list[dict[str, Any]] = []
    known = list(known or [])

    for i in range(max_planets):
        if len(current) < 100:
            log.info("Too few cadences left to search for signal %d", i + 1)
            break
        t = current.time.value
        baseline = float(np.nanmax(t) - np.nanmin(t))
        p_max = min(period_max, 0.5 * baseline)  # at least two transits
        if p_max <= period_min:
            log.info("Baseline %.1f d too short for P > %.2f d", baseline, period_min)
            break

        search_lc = bin_lightcurve(current) if len(current) > 20_000 else current
        log.info("Blind TLS search %d: %d points, P = %.2f-%.1f d", i + 1, len(search_lc), period_min, p_max)
        try:
            broad = search_period(search_lc, method=method, period_min=period_min,
                                  period_max=p_max, stellar=stellar)
        except Exception as exc:  # noqa: BLE001
            log.warning("Blind search %d failed: %s", i + 1, exc)
            break

        sde = broad.get("sde") or 0.0
        if record is not None:
            record.append(spectrum_summary(broad, search=i + 1, accepted=sde >= sde_threshold))
        if sde < sde_threshold:
            log.info("Search %d: best SDE %.1f below threshold %.1f; stopping", i + 1, sde, sde_threshold)
            break

        refined = _resolve_alias(current, broad, method=method, period_min=period_min,
                                 period_max=p_max, stellar=stellar)
        dup = next((k for k in known + detections if is_duplicate_signal(refined, k)), None)
        if dup is not None:
            log.warning("Search %d: P=%.6f d duplicates the known signal at P=%.6f d; masking it, "
                        "not accepting it", i + 1, refined["period"], dup["period"])
            width_dur = max(refined.get("duration_hr") or 0.0, dup.get("duration_hr") or 0.0) or None
            current = mask_transits(current, refined["period"], refined["epoch"], width_dur, width=3.0)
            continue
        refined["sde"] = sde                       # significance from the broad search
        refined["fap"] = broad.get("fap")
        refined["search_window"] = "broad"
        refined["source"] = "search"
        for key in ("tls_result", "tls_periods", "tls_power", "bls_result", "bls_periods", "bls_power"):
            if key in broad:
                refined[f"{key}_broad"] = broad[key]
        detections.append(refined)
        log.info("Signal %d: P=%.6f d, T0=%.4f, SDE=%.1f, SNR=%s", i + 1, refined["period"],
                 refined["epoch"], sde, refined.get("snr"))
        current = mask_transits(current, refined["period"], refined["epoch"], refined.get("duration_hr"))

    return detections


def spectrum_summary(det: dict[str, Any], **extra: Any) -> dict[str, Any]:
    """Plain-data record of one broad TLS search (periods, SDE spectrum, best peak)."""
    out = {"periods": [float(x) for x in det.get("tls_periods") or det.get("bls_periods") or []],
           "power": [float(x) for x in det.get("tls_power") or det.get("bls_power") or []],
           "period": det.get("period"), "epoch": det.get("epoch"), "sde": det.get("sde"),
           "snr": det.get("snr"), "fap": det.get("fap"), "duration_hr": det.get("duration_hr"),
           "method": det.get("method")}
    out.update(extra)
    return out


def is_duplicate_signal(new: dict[str, Any], old: dict[str, Any], *, max_ratio: int = 5,
                        period_tol: float = 2e-3) -> bool:
    """True if *new* repeats transits of *old*: equal period, or P_new/P_old = n or 1/n
    (n <= max_ratio) within ``period_tol`` (relative), with the transits of the longer-period
    signal falling on transits of the shorter one (within the larger T14)."""
    p1, p2 = float(new["period"]), float(old["period"])
    t1, t2 = float(new["epoch"]), float(old["epoch"])
    tol_t = max(new.get("duration_hr") or 0.0, old.get("duration_hr") or 0.0, 1.0) / 24.0
    p_short, t_short, t_long = (p1, t1, t2) if p1 <= p2 else (p2, t2, t1)
    ratio = max(p1, p2) / min(p1, p2)
    n = round(ratio)
    if n < 1 or n > max_ratio or abs(ratio / n - 1.0) > period_tol:
        return False
    k = round((t_long - t_short) / p_short)
    return abs(t_long - t_short - k * p_short) < tol_t


def _resolve_alias(lc: Any, broad: dict[str, Any], **kw: Any) -> dict[str, Any]:
    """Refine P×{1/3,1/2,1,2,3} on the unbinned light curve; keep the highest-SNR alias."""
    p0 = broad["period"]
    best, best_snr = None, -np.inf
    for f in (1 / 3, 1 / 2, 1, 2, 3):
        p = p0 * f
        if p < kw["period_min"] or p > kw["period_max"]:
            continue
        half = max(0.01, 0.02 * p)
        try:
            det = search_period(lc, method=kw["method"], period_min=max(kw["period_min"], p - half),
                                period_max=min(kw["period_max"], p + half), stellar=kw["stellar"])
        except Exception as exc:  # noqa: BLE001
            log.debug("Alias f=%.2f failed: %s", f, exc)
            continue
        snr = det.get("snr") or 0.0
        if det.get("transit_count", 2) < 2:
            continue
        if snr > best_snr:
            best, best_snr = det, snr
            best["alias_factor"] = f
    return best if best is not None else broad
