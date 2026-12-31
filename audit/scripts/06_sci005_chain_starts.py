"""Audit 06 (SCI-005 fix check): dispersed chain starts on the real exoplanet+celerite2 model,
then a short 4-chain NUTS run (200 tune / 200 draws, ~5 min). Synthetic data, no downloads."""
import numpy as np, time
from tess_pipeline.data.windows import FitData, window_mask
from tess_pipeline.inference.transit_model import build_model, find_map, dispersed_inits
import exoplanet as xo
rng = np.random.default_rng(3)
P, t0, k, b, rho = 3.2, 1500.7, 0.09, 0.35, 1.2
t = np.arange(1490, 1517, 2 / 1440); sec = np.zeros(t.size, int)
orb = xo.orbits.KeplerianOrbit(period=P, t0=t0, b=b, rho_star=rho, ror=k)
lc = xo.LimbDarkLightCurve(0.4, 0.2).get_light_curve(orbit=orb, r=k, t=t).eval()[:, 0]
flux = 1 + lc + rng.normal(0, 8e-4, t.size); err = np.full(t.size, 8e-4)
eph = [{"period": P + 0.0015, "epoch": t0 - 0.004, "duration_hr": 3.0, "depth": 0.007}]
w = window_mask(t, eph, window_t14=3, window_min_days=0.3)
data = FitData(t[w], flux[w], err[w], sec[w], [10], [2 / 1440], n_total=t.size)
model, info = build_model(data, eph, {"rho_star": 1.25, "rho_star_err": 0.15})
mp = find_map(model, info)
s = time.time(); inits = dispersed_inits(model, mp, 4, random_seed=42); print(f"dispersed_inits {time.time()-s:.1f}s")
lp = model.compile_logp()
for i, d in enumerate(inits):
    print(i, {k: np.round(np.asarray(v), 5).tolist() for k, v in d.items() if k in ("period","t0","log_ror","b_frac","log_t14","log_sigma_gp")})
# finite logp at constrained inits via model transform
ip = [model.initial_point() for _ in inits]
print("distinct starts:", len({tuple(np.concatenate([np.ravel(v) for v in d.values()]).round(8)) for d in inits}))
import pymc as pm
s = time.time()
with model:
    idata = pm.sample(draws=200, tune=200, chains=4, cores=4, init="adapt_full", initvals=inits,
                      random_seed=42, progressbar=False, var_names=["period", "t0", "rp_r_star", "b", "rho_star"])
import arviz as az
print(f"sampled in {time.time()-s:.0f}s")
print(az.summary(idata)[["mean", "sd", "r_hat", "ess_bulk"]])
print("divergences", int(idata.sample_stats["diverging"].values.sum()))
