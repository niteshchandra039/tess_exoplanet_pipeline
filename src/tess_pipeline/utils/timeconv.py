"""
utils/timeconv.py — Time-system helpers.

TESS light curves are in BTJD = BJD_TDB − 2 457 000. Catalogue ephemerides
(NASA Exoplanet Archive ``pl_tranmid``) are in full BJD. Mixing the two puts
the transit epoch millions of orbits away from the data (the v1 TOI-1094.01
failure), so every epoch must pass through :func:`to_btjd` before it is used.
"""

from __future__ import annotations

import math

BTJD_OFFSET = 2_457_000.0

# Any BTJD value for TESS is well below this; any full BJD value is well above.
_BJD_THRESHOLD = 2_000_000.0


def to_btjd(t: float | None) -> float | None:
    """Return *t* in BTJD, converting from BJD when needed.

    ``None`` and non-finite values pass through as ``None``.
    """
    if t is None:
        return None
    t = float(t)
    if not math.isfinite(t):
        return None
    return t - BTJD_OFFSET if t > _BJD_THRESHOLD else t


def shift_epoch_near(t0: float, period: float, t_ref: float) -> float:
    """Shift a transit epoch by an integer number of periods to lie closest to *t_ref*.

    Keeps the ephemeris identical while removing the huge period–epoch
    correlation that arises when t0 is far from the data.
    """
    n = round((t_ref - t0) / period)
    return t0 + n * period


def assert_epoch_consistent(t0: float, time_min: float, time_max: float, *, tol: float = 1.0e4) -> None:
    """Raise ``ValueError`` if *t0* is clearly in a different time system from the data."""
    if not (time_min - tol <= t0 <= time_max + tol):
        raise ValueError(
            f"Transit epoch {t0:.3f} is inconsistent with the light-curve time range "
            f"[{time_min:.3f}, {time_max:.3f}]; check BJD vs BTJD."
        )
