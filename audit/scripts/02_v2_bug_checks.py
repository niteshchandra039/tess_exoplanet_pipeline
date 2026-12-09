"""Audit 02: reproducible checks of suspected v2 defects (no MCMC, no network).

Each block prints PASS/FAIL-style evidence. Production code is imported, never modified.

  A  split-normal density prior: is the log-density continuous at the mode?
  B  secondary-eclipse depth after the Savitzky-Golay flattening used for vetting
  C  planetary-occultation upper bound: monochromatic 0.8 um vs band-integrated
  D  Gaia cross-match: TIC (J2000) coordinates vs Gaia DR3 epoch 2016.0
  E  archive ephemeris ordering: is the APC TOI always signal 0 (the one tabulated)?
  F  batch driver: APC list rows vs unique TICs (PBS array -J 0-480)
  G  prior support: APC depths implying k > 0.5 (upper bound of the k prior)
  H  derived-constant consistency: 52.91572 vs G
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

APC = pd.read_csv(ROOT / "apc_list" / "APC_list.csv")


def hdr(s):
    print("\n" + "=" * 78 + "\n" + s + "\n" + "=" * 78)


# ── A ─────────────────────────────────────────────────────────────────────────
hdr("A  split-normal stellar-density potential (transit_model.py:154-158)")
mu, em, ep = 1.0, 0.1, 0.3


def pipeline_logp(r):  # exactly the expression used in build_model
    sig = em if r < mu else ep
    return -0.5 * ((r - mu) / sig) ** 2 - math.log(sig)


def correct_logp(r):  # split normal, common normalisation sqrt(2/pi)/(em+ep)
    sig = em if r < mu else ep
    return -0.5 * ((r - mu) / sig) ** 2 + math.log(math.sqrt(2 / math.pi) / (em + ep))


eps = 1e-9
jump = pipeline_logp(mu + eps) - pipeline_logp(mu - eps)
print(f"pipeline: logp(mu+) - logp(mu-) = {jump:+.4f}  (density ratio {math.exp(jump):.3f}; should be 0 / 1)")
print(f"correct : logp(mu+) - logp(mu-) = {correct_logp(mu + eps) - correct_logp(mu - eps):+.4f}")
xs = np.linspace(mu - 6 * em, mu + 6 * ep, 200001)
for name, f in (("pipeline", pipeline_logp), ("correct", correct_logp)):
    p = np.exp([f(x) for x in xs]); p /= np.trapezoid(p, xs)
    print(f"{name:9s} prior mean = {np.trapezoid(xs * p, xs):.4f}, Pr(rho > mu) = {np.trapezoid(p[xs > mu], xs[xs > mu]):.3f}"
          f"  (split normal: Pr = ep/(em+ep) = {ep / (em + ep):.3f})")

# ── B ─────────────────────────────────────────────────────────────────────────
hdr("B  secondary eclipse after SG flattening (preprocess.py masks transits only)")
import lightkurve as lk  # noqa: E402

from tess_pipeline.data.preprocess import preprocess  # noqa: E402
from tess_pipeline.vetting.lightcurve_tests import secondary_eclipse_test  # noqa: E402

rng = np.random.default_rng(7)
t = np.arange(1500.0, 1527.0, 2 / 1440)
P, t0, true_sec = 3.7, 1501.3, 2000e-6
for t14_hr in (1.5, 3.0, 5.0, 8.0):
    half = 0.5 * t14_hr / 24
    ph = (t - t0 + 0.5 * P) % P - 0.5 * P
    f = np.ones_like(t) + rng.normal(0, 300e-6, t.size)
    f[np.abs(ph) < half] -= 0.01                                   # primary
    f[np.abs(np.abs(ph) - 0.5 * P) < half] -= true_sec             # secondary at phase 0.5
    lc = lk.LightCurve(time=t, flux=f, flux_err=np.full_like(t, 300e-6))
    lc.meta["SECTOR"] = 1
    flat = preprocess(lk.LightCurveCollection([lc]), period=P, epoch=t0,
                      ephemerides=[{"period": P, "epoch": t0, "duration_hr": t14_hr}], save_plots=False)
    raw = secondary_eclipse_test(t, f, np.full_like(t, 300e-6), period=P, epoch=t0, t14=t14_hr / 24)
    fl = secondary_eclipse_test(flat.time.value, flat.flux.value, flat.flux_err.value,
                                period=P, epoch=t0, t14=t14_hr / 24)
    print(f"T14={t14_hr:4.1f} h: injected {true_sec*1e6:.0f} ppm | unflattened {raw['depth_ppm_phase05']:7.0f} "
          f"| after pipeline flatten {fl['depth_ppm_phase05']:7.0f} ppm "
          f"(recovered {fl['depth_ppm_phase05']/(true_sec*1e6):.0%}, SNR {fl['snr_phase05']:.1f})")

# ── C ─────────────────────────────────────────────────────────────────────────
hdr("C  max planetary occultation: 0.8 um monochromatic vs TESS band (0.6-1.0 um top-hat)")
from tess_pipeline.vetting.lightcurve_tests import GEOMETRIC_ALBEDO_MAX, _planck, max_planet_occultation_ppm  # noqa: E402

lam = np.linspace(0.6e-6, 1.0e-6, 400)
for teff, a_rs, k in ((6000, 3.0, 0.12), (6000, 5.0, 0.1), (5000, 8.0, 0.1), (7500, 3.5, 0.1)):
    td = teff * math.sqrt(1 / a_rs) * (2 / 3) ** 0.25
    # photon-weighted band ratio: integrate lambda * B
    band = np.trapezoid([l * _planck(l, td) for l in lam], lam) / np.trapezoid([l * _planck(l, teff) for l in lam], lam)
    thermal_band = 1e6 * k**2 * band
    pipe = max_planet_occultation_ppm(k, a_rs, teff)
    refl = 1e6 * GEOMETRIC_ALBEDO_MAX * (k / a_rs) ** 2
    print(f"Teff={teff} a/R={a_rs} k={k}: T_day={td:.0f} K  pipeline bound {pipe:7.0f} ppm | "
          f"band-integrated bound {thermal_band + refl:7.0f} ppm  (ratio {(thermal_band + refl) / pipe:.2f})")

# ── D ─────────────────────────────────────────────────────────────────────────
hdr("D  Gaia match radius 5\" vs proper-motion offset 2000.0 -> 2016.0")
pm = np.hypot(APC.st_pmra.fillna(0), APC.st_pmdec.fillna(0))  # mas/yr
off = pm * 16.0 / 1000.0
print(f"APC TOIs: median offset {np.median(off):.2f}\", >1\": {(off > 1).sum()}, >2.5\": {(off > 2.5).sum()}, "
      f">5\" (target can never match): {(off > 5).sum()}; max {off.max():.1f}\"")
print("NOTE: requires that archive ra/dec are epoch J2000 (TIC v8 convention) - see report.")

# ── E ─────────────────────────────────────────────────────────────────────────
hdr("E  archive ordering: is the APC TOI planet 0 (the one collect_results tabulates)?")
from tess_pipeline.catalogs.nasa_archive import query_archive_all  # noqa: E402

bad = []
for tic in APC.tid.unique():
    res = query_archive_all(int(tic))
    if len(res) > 1:
        disp = [(r["toi"], r["tfopwg_disp"]) for r in res]
        if res[0]["tfopwg_disp"] != "APC":
            bad.append((int(tic), disp))
        print(f"TIC {tic}: signals fitted in this order {disp}")
print(f"-> hosts where planet 0 is NOT the APC: {len(bad)}")

# ── F ─────────────────────────────────────────────────────────────────────────
hdr("F  run_apc.py --index vs PBS -J 0-480")
tics = APC.tid.drop_duplicates()
print(f"rows={len(APC)}, unique TICs={len(tics)} -> valid --index 0..{len(tics)-1}; index 480 raises IndexError")
dup = APC[APC.tid.duplicated(keep=False)][["toi", "tid"]]
print("duplicated TIC rows:\n", dup.to_string(index=False))

# ── G ─────────────────────────────────────────────────────────────────────────
hdr("G  APC TOI depths vs the k <= 0.5 prior bound (depth 25 per cent)")
dep = APC.pl_trandep / 1e6
print(f"depth > 10%: {(dep > 0.10).sum()}, > 20%: {(dep > 0.20).sum()}, > 25%: {(dep > 0.25).sum()}; max {dep.max():.3f}")

# ── H ─────────────────────────────────────────────────────────────────────────
hdr("H  constant 52.91572 in a/R = (C rho P^2)^(1/3)  [parameters.py:331]")
from astropy import constants as c  # noqa: E402

C_true = c.G.cgs.value * 86400.0**2 / (3 * math.pi)
print(f"G P^2/(3 pi) with CODATA-2018 G = {C_true:.5f}; code uses 52.91572 -> a/R bias {(52.91572 / C_true) ** (1 / 3) - 1:+.2e}")
