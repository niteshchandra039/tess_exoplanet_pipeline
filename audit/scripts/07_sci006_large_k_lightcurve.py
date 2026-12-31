"""Audit 07 (SCI-006 fix check): is exoplanet's limb-darkened light curve correct for
0.5 < k <= 1 and grazing b up to 1 + k? Compared against batman (Kreidberg 2015) on the
same quadratic limb darkening and circular orbit. No MCMC, no network."""
import batman
import exoplanet as xo
import numpy as np

P, a, u = 3.0, 8.0, (0.4, 0.2)
t = np.linspace(-0.2, 0.2, 2001)
worst = 0.0
print(f"{'k':>5} {'b':>5} {'min flux (exo)':>15} {'max |exo - batman| ppm':>24}")
for k in (0.1, 0.3, 0.5, 0.7, 0.9, 1.0):
    for bf in (0.0, 0.5, 0.9, 0.99):
        b = bf * (1 + k)
        inc = np.degrees(np.arccos(b / a))
        pr = batman.TransitParams()
        pr.t0, pr.per, pr.rp, pr.a, pr.inc, pr.ecc, pr.w = 0.0, P, k, a, inc, 0.0, 90.0
        pr.u, pr.limb_dark = list(u), "quadratic"
        f_bm = batman.TransitModel(pr, t).light_curve(pr)
        orb = xo.orbits.KeplerianOrbit(period=P, t0=0.0, b=b, a=a, ror=k)
        f_xo = 1 + xo.LimbDarkLightCurve(*u).get_light_curve(orbit=orb, r=k, t=t).eval()[:, 0]
        d = 1e6 * np.max(np.abs(f_xo - f_bm))
        worst = max(worst, d)
        print(f"{k:5.2f} {b:5.2f} {f_xo.min():15.5f} {d:24.2f}")
print(f"worst disagreement: {worst:.2f} ppm")
