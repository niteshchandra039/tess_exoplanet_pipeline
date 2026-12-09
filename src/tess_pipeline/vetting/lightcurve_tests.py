"""
vetting/lightcurve_tests.py — Odd/even depth and secondary-eclipse tests.

Odd/even
    The posterior-median transit shape of planet *p* is used as a template;
    its amplitude is fitted separately to odd- and even-numbered transits in
    the detrended light curve (other planets removed). An eclipsing binary at
    twice the period shows a significant amplitude difference.

Secondary eclipse
    For every predicted occultation a box of the transit duration and a local
    quadratic baseline are fitted together (weighted least squares) to the
    normalised, *un-flattened* flux within ±2 T14 of the event; all transits
    are masked. Event depths are combined by inverse variance, and the error
    is inflated by the event-to-event scatter (red noise). Fitting the
    baseline and the box together keeps a filter from absorbing the eclipse:
    Savitzky-Golay flattening with only the transits masked removed 45–71 per
    cent of a phase-0.5 eclipse (audit SCI-001). Reported are the depth at
    phase 0.5 and the most significant dip anywhere in 0.2–0.8. The depth is
    compared with the largest occultation a planet could produce (thermal
    emission of a zero-albedo, no-redistribution dayside plus reflection
    with geometric albedo 0.5) in the TESS band. ``method="box"`` keeps the
    old global box scan, which is valid only on data in which the eclipse
    was protected from detrending.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np

H = 6.62607015e-34
C = 2.99792458e8
KB = 1.380649e-23
TESS_LAMBDA_M = 0.80e-6       # effective wavelength used for the thermal ratio
GEOMETRIC_ALBEDO_MAX = 0.5


def _planck(lam: float, temp: float) -> float:
    x = H * C / (lam * KB * temp)
    return 1.0 / (lam**5 * np.expm1(min(x, 700.0)))


def max_planet_occultation_ppm(k: float, a_rs: float, teff: float | None) -> float | None:
    """Upper bound on a planet's occultation depth in the TESS band (ppm)."""
    if not (k and a_rs and a_rs > 1 and teff):
        return None
    t_day = teff * math.sqrt(1.0 / a_rs) * (2.0 / 3.0) ** 0.25
    thermal = k**2 * _planck(TESS_LAMBDA_M, t_day) / _planck(TESS_LAMBDA_M, teff)
    reflected = GEOMETRIC_ALBEDO_MAX * (k / a_rs) ** 2
    return 1e6 * (thermal + reflected)


def _robust_std(x: np.ndarray) -> float:
    return float(1.4826 * np.median(np.abs(x - np.median(x)))) if len(x) else float("nan")


def odd_even_test(
    time: np.ndarray,
    detrended: np.ndarray,
    flux_err: np.ndarray,
    template: np.ndarray,
    *,
    period: float,
    epoch: float,
    t14: float,
) -> dict[str, Any]:
    """Fit the transit template amplitude to odd and even transits separately."""
    phase = (time - epoch + 0.5 * period) % period - 0.5 * period
    n = np.round((time - epoch) / period).astype(int)
    intr = np.abs(phase) < 0.5 * t14
    delta = template - 1.0
    resid = detrended - template
    sig = np.maximum(flux_err, _robust_std(resid[~intr]) if (~intr).sum() > 20 else flux_err)

    out: dict[str, Any] = {}
    for name, par in (("odd", 1), ("even", 0)):
        m = intr & (np.mod(n, 2) == par) & (np.abs(delta) > 0)
        if m.sum() < 5:
            out[f"amp_{name}"] = out[f"amp_{name}_err"] = None
            out[f"n_{name}"] = int(len(np.unique(n[m])))
            continue
        w = delta[m] ** 2 / sig[m] ** 2
        amp = float(np.sum((detrended[m] - 1.0) * delta[m] / sig[m] ** 2) / np.sum(w))
        out[f"amp_{name}"] = amp
        out[f"amp_{name}_err"] = float(1.0 / np.sqrt(np.sum(w)))
        out[f"n_{name}"] = int(len(np.unique(n[m])))
    if out.get("amp_odd") is not None and out.get("amp_even") is not None:
        diff = out["amp_odd"] - out["amp_even"]
        err = math.hypot(out["amp_odd_err"], out["amp_even_err"])
        out["odd_even_sigma"] = float(abs(diff) / err) if err > 0 else None
    else:
        out["odd_even_sigma"] = None
    return out


def _local_box_depth(
    t: np.ndarray, f: np.ndarray, s: np.ndarray, *, period: float, epoch: float, t14: float,
    phase: float, half_window: float, order: int = 2,
) -> tuple[float | None, float | None, int]:
    """Combined depth of a box at ``phase`` fitted with a local polynomial baseline per event.

    ``t`` must be sorted with transits already removed. An event is used only if at least half
    of the box is covered and there are >= 5 baseline points on each side of it. Returns
    (depth, error, number of events used).
    """
    if t.size < 10:
        return None, None, 0
    cadence = float(np.median(np.diff(t)))
    n_min_in = max(3, int(0.5 * t14 / cadence))
    n0 = int(np.floor((t[0] - epoch) / period - phase)) - 1
    n1 = int(np.ceil((t[-1] - epoch) / period - phase)) + 1
    depths, variances = [], []
    for n in range(n0, n1 + 1):
        tc = epoch + (n + phase) * period
        lo, hi = np.searchsorted(t, [tc - half_window, tc + half_window])
        if hi - lo < 10:
            continue
        dt = t[lo:hi] - tc
        inb = np.abs(dt) < 0.5 * t14
        if inb.sum() < n_min_in or (dt[~inb] < 0).sum() < 5 or (dt[~inb] > 0).sum() < 5:
            continue
        x = dt / half_window
        A = np.column_stack([x**j for j in range(order + 1)] + [-inb.astype(float)])
        y, w = f[lo:hi], 1.0 / s[lo:hi]
        for _ in range(3):  # fit, clip > 5 sigma residuals, refit
            coef = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)[0]
            r = y - A @ coef
            ok = np.abs(r) < 5.0 * max(_robust_std(r), 1e-12)
            if ok.all():
                break
            A, y, w = A[ok], y[ok], w[ok]
        if A[:, -1].sum() > -n_min_in or len(y) <= A.shape[1]:
            continue
        Aw = A * w[:, None]
        cov = np.linalg.pinv(Aw.T @ Aw)
        chi2_red = float(np.sum(((y - A @ coef) * w) ** 2) / (len(y) - A.shape[1]))
        depths.append(coef[-1])
        variances.append(cov[-1, -1] * max(1.0, chi2_red))
    if not depths:
        return None, None, 0
    d, v = np.asarray(depths), np.asarray(variances)
    wt = 1.0 / v
    depth = float(np.sum(wt * d) / np.sum(wt))
    err = float(1.0 / np.sqrt(np.sum(wt)))
    if len(d) > 1:  # event-to-event scatter beyond the formal errors -> red noise
        err *= math.sqrt(max(1.0, float(np.sum(wt * (d - depth) ** 2) / (len(d) - 1))))
    return depth, err, len(d)


def secondary_eclipse_test(
    time: np.ndarray,
    flux: np.ndarray,
    flux_err: np.ndarray | None,
    *,
    period: float,
    epoch: float,
    t14: float,
    mask_ephemerides: list[dict[str, Any]] | None = None,
    phase_range: tuple[float, float] = (0.2, 0.8),
    method: str = "local",
) -> dict[str, Any]:
    """Search for an occultation in normalised flux (see module docstring).

    ``method="local"`` (default) fits a quadratic baseline and a box per event and should be
    given un-flattened flux. ``method="box"`` is the global box scan for flattened flux.
    """
    if method not in ("local", "box"):
        raise ValueError(f"unknown method {method!r}")
    t = np.asarray(time, float)
    f = np.asarray(flux, float)
    e = np.asarray(flux_err, float) if flux_err is not None else np.full_like(f, np.nan)
    good = np.isfinite(t) & np.isfinite(f)
    t, f, e = t[good], f[good], e[good]
    order = np.argsort(t)
    t, f, e = t[order], f[order], e[order]

    # mask every known transit (±0.75 T14) including this planet's
    keep = np.ones(len(t), bool)
    for eph in (mask_ephemerides or []) + [{"period": period, "epoch": epoch, "duration_hr": 24 * t14}]:
        P, t0 = eph["period"], eph["epoch"]
        d = (eph.get("duration_hr") or 3.0) / 24.0
        ph = (t - t0 + 0.5 * P) % P - 0.5 * P
        keep &= np.abs(ph) > 0.75 * d
    t, f, e = t[keep], f[keep], e[keep]
    empty = {"depth_ppm_phase05": None, "depth_err_ppm": None, "snr_phase05": None,
             "max_snr": None, "phase_max_snr": None, "n_events_phase05": 0, "method": method}
    if len(t) < 50:
        return empty

    half = 0.5 * t14 / period
    grid = np.arange(phase_range[0], phase_range[1], max(half / 2.0, 1e-3))

    if method == "local":
        scatter = _robust_std(np.diff(f)) / math.sqrt(2.0)  # point-to-point, insensitive to trends
        sig = np.where(np.isfinite(e) & (e > 0), e, scatter)
        sig = np.maximum(sig, 1e-6)
        hw = 2.0 * t14

        def fit(ph0: float) -> tuple[float | None, float | None, int]:
            return _local_box_depth(t, f, sig, period=period, epoch=epoch, t14=t14, phase=ph0,
                                    half_window=hw)
    else:
        phase = ((t - epoch) / period) % 1.0
        scatter = _robust_std(f - np.median(f))
        sig = np.where(np.isfinite(e) & (e > 0), np.maximum(e, 0.0), scatter)
        sig = np.maximum(sig, 1e-6)
        base = np.median(f)

        def fit(ph0: float) -> tuple[float | None, float | None, int]:
            dph = np.abs((phase - ph0 + 0.5) % 1.0 - 0.5)
            m = dph < half
            if m.sum() < 5:
                return None, None, 0
            w = 1.0 / sig[m] ** 2
            depth = float(base - np.sum(f[m] * w) / np.sum(w))
            # scale error by the ratio of white-noise to actual scatter in-box
            err = float(max(1.0 / np.sqrt(np.sum(w)), scatter / np.sqrt(m.sum())))
            return depth, err, int(len(np.unique(np.floor((t[m] - epoch) / period))))

    d05, e05, n05 = fit(0.5)
    best_snr, best_ph = -np.inf, None
    for ph0 in grid:
        d, er, _ = fit(float(ph0))
        if d is not None and er and d / er > best_snr:
            best_snr, best_ph = d / er, float(ph0)
    return {
        "depth_ppm_phase05": None if d05 is None else 1e6 * d05,
        "depth_err_ppm": None if e05 is None else 1e6 * e05,
        "snr_phase05": None if d05 is None else d05 / e05,
        "max_snr": None if best_ph is None else float(best_snr),
        "phase_max_snr": best_ph,
        "n_events_phase05": n05,
        "method": method,
    }
