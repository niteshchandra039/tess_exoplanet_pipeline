"""
transit/tls.py — Transit Least Squares period search.

Wraps the ``transitleastsquares`` package (Hippke et al. 2019).
TLS uses realistic limb-darkened transit templates and achieves
~10-17% higher recovery rates for small planets vs BLS.

Reference: Hippke et al. 2019, A&A 623, A39
           https://doi.org/10.1051/0004-6361/201834672
"""

from __future__ import annotations

from typing import Any

from tess_pipeline.exceptions import PeriodSearchError
from tess_pipeline.utils.logging import get_logger

log = get_logger(__name__)


def optimized_final_T0_fit(signal, depth, t, y, dy, period, T0_fit_margin, show_progress_bar, verbose):
    """
    Optimized version of transitleastsquares.stats.final_T0_fit
    that uses a coarse-to-fine search grid to find T0 in ~100x fewer steps,
    avoiding redundant sorting and scaling with total number of data points.
    """
    import numpy as np
    from transitleastsquares.core import fold
    import transitleastsquares.tls_constants as tls_constants

    dur = len(signal)
    scale = tls_constants.SIGNAL_DEPTH / (1.0 - depth)
    signal = 1.0 - ((1.0 - signal) / scale)
    
    # Calculate median cadence
    cadence = float(np.median(np.diff(t)))
    transit_dur_days = dur * cadence
    
    # Coarse search step is 30% of transit duration (physically motivated, doesn't miss transit)
    coarse_step = 0.3 * transit_dur_days
    
    n_coarse = int(np.ceil(period / coarse_step))
    n_coarse = max(100, min(3000, n_coarse))
    
    T0_coarse = np.linspace(
        start=np.min(t), stop=np.min(t) + period, num=n_coarse
    )
    
    if verbose:
        log.info("Optimized T0 search: running coarse pass with %d points...", n_coarse)

    residuals_lowest = float("inf")
    T0_best_coarse = 0.0
    signal_ootr = np.ones(len(y[dur:]))

    for Tx in T0_coarse:
        phases = fold(time=t, period=period, T0=Tx)
        sort_index = np.argsort(phases, kind="mergesort")
        flux = y[sort_index]
        dy_sorted = dy[sort_index]

        roll_cadences = int(dur / 2) + 1
        flux = np.concatenate([flux[-roll_cadences:], flux[:-roll_cadences]])
        dy_sorted = np.concatenate([dy_sorted[-roll_cadences:], dy_sorted[:-roll_cadences]])

        residuals_intransit = np.sum((flux[:dur] - signal) ** 2 / dy_sorted[:dur] ** 2)
        residuals_ootr = np.sum((flux[dur:] - signal_ootr) ** 2 / dy_sorted[dur:] ** 2)
        residuals_total = residuals_intransit + residuals_ootr

        if residuals_total < residuals_lowest:
            residuals_lowest = residuals_total
            T0_best_coarse = Tx

    # Fine search around the best coarse T0
    fine_width = period / n_coarse
    n_fine = 300
    T0_fine = np.linspace(
        start=T0_best_coarse - fine_width, stop=T0_best_coarse + fine_width, num=n_fine
    )
    
    if verbose:
        log.info("Optimized T0 search: running fine pass with %d points around T0=%.4f...", n_fine, T0_best_coarse)

    T0_best_fine = T0_best_coarse
    for Tx in T0_fine:
        phases = fold(time=t, period=period, T0=Tx)
        sort_index = np.argsort(phases, kind="mergesort")
        flux = y[sort_index]
        dy_sorted = dy[sort_index]

        roll_cadences = int(dur / 2) + 1
        flux = np.concatenate([flux[-roll_cadences:], flux[:-roll_cadences]])
        dy_sorted = np.concatenate([dy_sorted[-roll_cadences:], dy_sorted[:-roll_cadences]])

        residuals_intransit = np.sum((flux[:dur] - signal) ** 2 / dy_sorted[:dur] ** 2)
        residuals_ootr = np.sum((flux[dur:] - signal_ootr) ** 2 / dy_sorted[dur:] ** 2)
        residuals_total = residuals_intransit + residuals_ootr

        if residuals_total < residuals_lowest:
            residuals_lowest = residuals_total
            T0_best_fine = Tx

    return T0_best_fine


def run_tls(
    lc: Any,
    *,
    period_min: float = 0.5,
    period_max: float = 100.0,
    stellar: dict[str, Any] | None = None,
    oversampling_factor: int = 3,
    duration_grid_step: float = 1.1,
    n_transits_min: int = 2,
    use_threads: int | None = None,
) -> dict[str, Any]:
    """
    Run Transit Least Squares on *lc*.

    The period grid is TLS's own optimal-frequency grid (Ofir 2014) with the
    given oversampling factor. A narrow range (< 0.5 d) is a *refinement*:
    the grid is made dense enough to resolve the peak, and the SDE/FAP of a
    narrow window are not significance measures (``search_window="narrow"``).

    Returns
    -------
    dict with period, epoch (BTJD), duration_hr, depth (fractional), sde, snr,
    fap (TLS bootstrap calibration; broad search only), odd_even_mismatch,
    transit_count, search_window and _raw (the TLS result object).
    """
    try:
        from transitleastsquares import transitleastsquares
    except ImportError as exc:
        raise PeriodSearchError(
            "transitleastsquares is required for TLS search. "
            "Install with: pip install transitleastsquares"
        ) from exc

    import numpy as np

    from tess_pipeline.utils.cpus import available_cpus

    time = np.asarray(lc.time.value, dtype=float)
    flux = np.asarray(lc.flux.value, dtype=float)
    flux_err = np.asarray(lc.flux_err.value, dtype=float) if lc.flux_err is not None else None
    good = np.isfinite(time) & np.isfinite(flux)
    if flux_err is not None:
        good &= np.isfinite(flux_err) & (flux_err > 0)
        flux_err = flux_err[good]
    time, flux = time[good], flux[good]

    narrow = (period_max - period_min) < 0.5
    kwargs: dict[str, Any] = {
        "period_min": period_min,
        "period_max": period_max,
        "duration_grid_step": duration_grid_step,
        "use_threads": use_threads or available_cpus(),
        "show_progress_bar": False,
    }
    if narrow:
        span = float(time.max() - time.min())
        p_mid = 0.5 * (period_min + period_max)
        half_w = 0.5 * (period_max - period_min)
        kwargs["oversampling_factor"] = int(np.clip(1.5 * p_mid**2 / (half_w * max(1.0, span)), 3, 300))
    else:
        kwargs["oversampling_factor"] = oversampling_factor
        kwargs["n_transits_min"] = n_transits_min

    if stellar is not None:
        for key, tls_key in (("r_star", "R_star"), ("m_star", "M_star")):
            val, err = stellar.get(key), stellar.get(f"{key}_err")
            if val:
                width = 3 * (err if err else 0.3 * val)
                kwargs[tls_key] = val
                kwargs[f"{tls_key}_min"] = max(0.05, val - width)
                kwargs[f"{tls_key}_max"] = val + width

    original_final_T0_fit = None
    try:
        # TLS ignores very narrow ranges (< MINIMUM_PERIOD_GRID_SIZE points) and
        # silently searches the full range instead; allow narrow refinement.
        import transitleastsquares.main as tls_main
        import transitleastsquares.stats as tls_stats
        import transitleastsquares.tls_constants as tls_constants

        tls_constants.MINIMUM_PERIOD_GRID_SIZE = 0
        # Coarse-to-fine T0 fit: same estimator, far fewer evaluations on long baselines.
        original_final_T0_fit = tls_stats.final_T0_fit
        tls_stats.final_T0_fit = optimized_final_T0_fit
        tls_main.final_T0_fit = optimized_final_T0_fit

        model = transitleastsquares(time, flux, flux_err)
        results = model.power(**kwargs)
    except Exception as exc:  # noqa: BLE001
        raise PeriodSearchError(f"TLS failed: {exc}") from exc
    finally:
        if original_final_T0_fit is not None:
            import transitleastsquares.main as tls_main
            import transitleastsquares.stats as tls_stats

            tls_stats.final_T0_fit = original_final_T0_fit
            tls_main.final_T0_fit = original_final_T0_fit

    def _f(x):
        try:
            v = float(x)
            return v if np.isfinite(v) else None
        except (TypeError, ValueError):
            return None

    depth = _f(results.depth)
    if depth is not None:
        depth = 1.0 - depth  # TLS reports the in-transit flux level
    out = {
        "period": float(results.period),
        "epoch": float(results.T0),
        "duration_hr": float(results.duration) * 24.0,
        "depth": depth,
        "sde": _f(results.SDE),
        "snr": _f(results.snr),
        "fap": None if narrow else _f(getattr(results, "FAP", None)),
        "odd_even_mismatch": _f(getattr(results, "odd_even_mismatch", None)),
        "transit_count": int(getattr(results, "distinct_transit_count", 0) or 0),
        "search_window": "narrow" if narrow else "broad",
        "_raw": results,
    }
    log.info("TLS (%s): P=%.6f d, T0=%.4f, T14=%.2f h, depth=%s, SDE=%s, SNR=%s",
             out["search_window"], out["period"], out["epoch"], out["duration_hr"],
             depth, out["sde"], out["snr"])
    return out
