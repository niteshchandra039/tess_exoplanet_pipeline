"""Audit 03: what TOI refinement does when the catalogue period lies outside [period_min, period_max].

period.py:140-142 clamps the refinement window to the config range (0.5-100 d), which inverts
it for ultra-short (P < 0.5 d) or long (P > 100 d) APCs. Synthetic USP light curve, no network.
"""
import sys
from pathlib import Path

import lightkurve as lk
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from tess_pipeline.transit.detection import search_period  # noqa: E402

rng = np.random.default_rng(1)
t = np.arange(1500.0, 1527.0, 2 / 1440)
P, t0 = 0.3329, 1500.1
ph = (t - t0 + 0.5 * P) % P - 0.5 * P
f = 1 + rng.normal(0, 5e-4, t.size)
f[np.abs(ph) < 0.4 / 24 / 2] -= 0.02
lc = lk.LightCurve(time=t, flux=f, flux_err=np.full_like(t, 5e-4))
half = max(min(0.01, 0.002 * P), 0.0)
lo, hi = max(0.5, P - half), min(100.0, P + half)
print(f"catalogue P={P}, refinement range passed to TLS: [{lo:.4f}, {hi:.4f}] (inverted: {lo > hi})")
try:
    det = search_period(lc, method="tls", period_min=lo, period_max=hi, is_archive=True)
    print(f"TLS returned P={det['period']:.5f} d (true {P}), T0={det['epoch']:.4f}, SDE={det['sde']}, source={det['source']}")
except Exception as exc:  # noqa: BLE001
    print("TLS raised -> pipeline falls back to the catalogue ephemeris:", type(exc).__name__, exc)
