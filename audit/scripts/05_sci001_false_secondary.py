"""Audit 05 (SCI-001 fix check): does protecting phase 0.5 during flattening create spurious
secondaries under stellar variability? No secondary is injected; compare the phase-0.5 depth
and SNR with protect_occultation False (old behaviour) vs True (fix)."""
from __future__ import annotations

import sys
from pathlib import Path

import lightkurve as lk
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from tess_pipeline.data.preprocess import preprocess  # noqa: E402
from tess_pipeline.vetting.lightcurve_tests import secondary_eclipse_test  # noqa: E402

t = np.arange(1500.0, 1527.0, 2 / 1440)
P, t0, t14_hr = 3.7, 1501.3, 3.0
ph = (t - t0 + 0.5 * P) % P - 0.5 * P
for prot, amp in ((2.0, 0.003), (5.0, 0.005), (1.2, 0.002), (P, 0.003)):  # last: rotation = orbital P
    snr = {False: [], True: []}
    for seed in range(5):
        rng = np.random.default_rng(seed)
        f = 1 + amp * np.sin(2 * np.pi * t / prot + seed) + rng.normal(0, 3e-4, t.size)
        f[np.abs(ph) < t14_hr / 48] -= 0.01
        lc = lk.LightCurve(time=t, flux=f, flux_err=np.full_like(t, 3e-4))
        for flag in (False, True):
            fl = preprocess(lk.LightCurveCollection([lc]), ephemerides=[{"period": P, "epoch": t0, "duration_hr": t14_hr}],
                            protect_occultation=flag, save_plots=False)
            o = secondary_eclipse_test(fl.time.value, fl.flux.value, fl.flux_err.value, period=P, epoch=t0, t14=t14_hr / 24)
            snr[flag].append((o["depth_ppm_phase05"], o["snr_phase05"]))
    for flag in (False, True):
        d = np.array(snr[flag])
        print(f"P_rot={prot:4.2f} d amp={amp*1e6:5.0f} ppm protect={flag!s:5}: depth {d[:,0].mean():+7.1f} ppm "
              f"(rms {d[:,0].std():5.1f}), |SNR| max {np.abs(d[:,1]).max():5.2f}")
