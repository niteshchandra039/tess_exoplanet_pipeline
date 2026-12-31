"""Audit 08 (SCI-006 fix check): staged MAP of the v2 model on an injected grazing EB-like
eclipse with k = 0.6 (old bound 0.5) and b = 1.2. The MAP k must not sit at a prior edge.
Synthetic data, no network, no MCMC (~2-5 min including compilation)."""
import exoplanet as xo
import numpy as np

from tess_pipeline.data.windows import FitData, window_mask
from tess_pipeline.inference.transit_model import K_MAX, build_model, find_map

rng = np.random.default_rng(5)
P, t0, k, b, rho = 2.7, 1500.4, 0.6, 1.2, 1.4
t = np.arange(1490, 1517, 2 / 1440)
orb = xo.orbits.KeplerianOrbit(period=P, t0=t0, b=b, rho_star=rho, ror=k)
lc = xo.LimbDarkLightCurve(0.4, 0.2).get_light_curve(orbit=orb, r=k, t=t).eval()[:, 0]
flux = 1 + lc + rng.normal(0, 5e-4, t.size)
depth = -lc.min()
dur = P / np.pi * np.arcsin(np.sqrt((1 + k) ** 2 - b**2) / orb.a.eval()) * 24
print(f"injected k={k}, b={b}: depth {depth*1e6:.0f} ppm, T14 {dur:.2f} h")
eph = [{"period": P, "epoch": t0, "duration_hr": dur, "depth": depth}]
w = window_mask(t, eph, window_t14=3, window_min_days=0.3)
data = FitData(t[w], flux[w], np.full(w.sum(), 5e-4), np.zeros(w.sum(), int), [1], [2 / 1440], n_total=t.size)
model, info = build_model(data, eph, {"rho_star": rho, "rho_star_err": 0.2})
mp = find_map(model, info)
k_map = float(np.exp(mp["log_ror"][0]))
b_map = float(mp["b_frac"][0] * (1 + k_map))
print(f"MAP k = {k_map:.3f}, b = {b_map:.3f}  (K_MAX = {K_MAX}; old bound 0.5)")
print("PASS" if 0.52 < k_map < 0.9 * K_MAX else "FAIL: MAP k at or near a prior edge")
