"""Audit 01: independently recompute derived quantities for every pilot_v1 target.

Reads only runs/pilot_v1 (read-only). For each target compares the values stored in
*_metadata.json with values recomputed here from posterior_samples.npz and the stored
stellar parameters, using astropy constants (IAU 2015 nominal values).

Checks
  * a/R* from (rho*, P) via Kepler's third law:  (a/R)^3 = G rho P^2 / (3 pi)
  * rho* implied by the sampled (T14, b, k, P) (circular-orbit Winn 2010 eq. 14)
    against the stored rho_star samples (v1 multi-planet averaging check)
  * R_p = k R*, T_eq (A_B = 0, full redistribution), a [AU]
  * classification inputs: median b vs 1 - median k, Pr(b > 1 - k)
  * k at the upper prior bound (0.5) and T14 at the v1 upper bound (0.5 d)
Output: audit/results/01_pilot_recompute.csv and a printed summary.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import constants as c
from astropy import units as u

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "runs" / "pilot_v1"

G = c.G.cgs.value
DAY = 86400.0
RSUN_REARTH = (c.R_sun / c.R_earth).decompose().value       # nominal R_sun / R_earth(equatorial)
RSUN_AU = (c.R_sun / u.au).decompose().value
APC = pd.read_csv(ROOT / "apc_list" / "APC_list.csv")


def a_rs_from_rho(rho, P):
    return (G * rho * (P * DAY) ** 2 / (3 * np.pi)) ** (1 / 3)


def rho_from_t14(t14, P, k, b):
    s = np.sin(np.pi * t14 / P)
    a = np.sqrt(b**2 + ((1 + k) ** 2 - b**2) / s**2)
    return 3 * np.pi * a**3 / (G * (P * DAY) ** 2), a


rows = []
for d in sorted(RUN.glob("TIC *")):
    tic = int(d.name.split()[-1])
    meta = list(d.glob("*_metadata.json"))
    npz = d / "data_for_plots" / "posterior_samples.npz"
    if not meta or not npz.exists():
        rows.append({"tic": tic, "status": "no products"})
        continue
    m = json.loads(meta[0].read_text())
    z = np.load(npz)
    st = m["stellar"]
    pl = (m.get("planets") or [{}])[0]
    npl = z["rp_r_star"].shape[-1] if z["rp_r_star"].ndim == 3 else 1

    def s(name, i=0):
        a = z[name]
        return (a[..., i] if a.ndim == 3 else a).ravel()

    k, b, P = s("rp_r_star"), s("b"), s("period")
    rho = z["rho_star"].ravel()
    a_rs = a_rs_from_rho(rho, P)
    r = {"tic": tic, "status": "ok", "npl": npl,
         "toi": float(APC[APC.tid == tic].toi.iloc[0]) if (APC.tid == tic).any() else None}

    # 1. a/R*
    r["a_rs_pipe"] = pl.get("a_r_star")
    r["a_rs_indep"] = float(np.median(a_rs))
    r["a_rs_reldiff"] = r["a_rs_indep"] / r["a_rs_pipe"] - 1 if r["a_rs_pipe"] else None

    # 2. rho implied by sampled T14 for planet 0 vs stored rho
    if "t14" in z.files:
        rho_t, _ = rho_from_t14(s("t14"), P, k, b)
        r["rho_from_t14_p0"] = float(np.median(rho_t))
        r["rho_stored"] = float(np.median(rho))
        r["rho_t14_over_stored"] = float(np.median(rho_t / rho))

    # 3. R_p, T_eq, a
    R = st.get("r_star")
    r["r_star"] = R
    r["r_star_src"] = st.get("r_star_source")
    r["m_star_src"] = st.get("m_star_source")
    r["st_method"] = st.get("method")
    r["rp_pipe"] = pl.get("rp_earth")
    r["rp_indep_nominal"] = float(np.median(k) * R * RSUN_REARTH) if R else None
    r["teq_pipe"] = pl.get("t_eq")
    T = st.get("teff")
    r["teq_indep"] = float(np.median(T * np.sqrt(1 / (2 * a_rs)))) if T else None
    r["a_au_pipe"] = pl.get("a_au")
    r["a_au_indep"] = float(np.median(a_rs * R * RSUN_AU)) if R else None

    # 4. classification inputs
    r["k_med"], r["b_med"] = float(np.median(k)), float(np.median(b))
    r["class_G_median_rule"] = bool(r["b_med"] > 1 - r["k_med"])
    r["p_grazing"] = float(np.mean(b > 1 - k))
    r["frac_k_gt_0.45"] = float(np.mean(k > 0.45))
    if "t14" in z.files:
        r["t14_med_hr"] = float(np.median(s("t14")) * 24)
        r["frac_t14_gt_0.45d"] = float(np.mean(s("t14") > 0.45))
    r["rho_prior"] = st.get("rho_star")
    r["rho_prior_err"] = st.get("rho_star_err")
    rows.append(r)

df = pd.DataFrame(rows)
out = ROOT / "audit" / "results" / "01_pilot_recompute.csv"
df.to_csv(out, index=False)
pd.set_option("display.width", 250, "display.max_columns", 40)
ok = df[df.status == "ok"]
print(ok[["tic", "toi", "npl", "a_rs_reldiff", "rho_t14_over_stored", "rp_pipe", "rp_indep_nominal",
          "teq_pipe", "teq_indep", "k_med", "b_med", "p_grazing", "frac_k_gt_0.45",
          "t14_med_hr", "frac_t14_gt_0.45d", "r_star_src", "m_star_src", "st_method"]].round(4).to_string())
print("\nmax |a/R rel diff|:", ok.a_rs_reldiff.abs().max())
print("max |Rp rel diff|:", (ok.rp_indep_nominal / ok.rp_pipe - 1).abs().max())
print("max |Teq rel diff|:", (ok.teq_indep / ok.teq_pipe - 1).abs().max())
print("written", out, file=sys.stderr)
