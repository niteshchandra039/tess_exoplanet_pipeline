"""Audit 04: benchmark table for representative pilot targets (read-only).

Columns per parameter
  reference : NASA Exoplanet Archive TOI table (2026-06-28 export; SPOC/TOI values, not a
              literature solution) -- R*, R_p, T_eq, depth
  pipeline  : runs/pilot_v1 *_metadata.json (v1 pipeline)
  indep     : recomputed here with astropy constants from the pipeline posterior samples
              and the pipeline's own stellar inputs (tests the arithmetic), plus
              R_p from the TOI depth and TOI R*  (tests the k <-> depth chain)
No planet masses exist (no RV data in this project): mass, bulk density and K are N/A.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import constants as c
from astropy import units as u

ROOT = Path(__file__).resolve().parents[2]
APC = pd.read_csv(ROOT / "apc_list" / "APC_list.csv")
TARGETS = {148914726: "TOI-1179.01 (small planet, priority)", 207081058: "TOI-121.01",
           101230735: "TOI-1060.01 (V-shaped)", 427508467: "TOI-1012.01 (grazing, large errors)",
           381979901: "TOI-1085.01 (density tension, invented M*)"}
G = c.G.cgs.value
RS_RE = (c.R_sun / c.R_earth).decompose().value
RS_AU = (c.R_sun / u.au).decompose().value

rows = []
for tic, label in TARGETS.items():
    d = ROOT / "runs" / "pilot_v1" / f"TIC {tic}"
    m = json.loads(next(d.glob("*_metadata.json")).read_text())
    z = np.load(d / "data_for_plots" / "posterior_samples.npz")
    st, pl = m["stellar"], m["planets"][0]
    ref = APC[APC.tid == tic].iloc[0]
    k, P, rho = z["rp_r_star"][..., 0].ravel(), z["period"][..., 0].ravel(), z["rho_star"].ravel()
    b = z["b"][..., 0].ravel()
    a_rs = (G * rho * (P * 86400) ** 2 / (3 * np.pi)) ** (1 / 3)
    rng = np.random.default_rng(0)
    Rs = st["r_star"] + (st.get("r_star_err") or 0) * rng.standard_normal(k.size)
    Ts = st["teff"] + (st.get("teff_err") or 0) * rng.standard_normal(k.size)

    def q(x):
        lo, me, hi = np.percentile(x, [16, 50, 84])
        return f"{me:.3g} +{hi-me:.2g}/-{me-lo:.2g}"

    def pp(key):
        v = pl.get(key)
        return f"{v:.3g} +{pl[key+'_84']-v:.2g}/-{v-pl[key+'_16']:.2g}" if v is not None else "--"

    rp_depth = np.sqrt(ref.pl_trandep * 1e-6) * ref.st_rad * RS_RE
    add = lambda p, r, pi, ind, note="": rows.append(  # noqa: E731
        {"target": label, "parameter": p, "reference (TOI table)": r, "pipeline (v1)": pi,
         "independent": ind, "note": note})
    add("R* [R_sun]", f"{ref.st_rad:.3g}", f"{st['r_star']:.3g} ± {st.get('r_star_err') or float('nan'):.2g}",
        "-- (input)", f"pipeline source: {st.get('r_star_source')}")
    add("M* [M_sun]", "N/A in TOI table", f"{st['m_star']:.3g}", "-- (input)", f"source: {st.get('m_star_source')}")
    add("rho* [g/cc]", "--", pp("rho_star"), q(rho), f"prior {st.get('rho_star'):.3g} ± {st.get('rho_star_err') or float('nan'):.2g}")
    add("Rp/R*", f"{np.sqrt(ref.pl_trandep*1e-6):.3g} (sqrt depth)", pp("rp_r_star"), q(k),
        f"Pr(b>1-k)={np.mean(b > 1 - k):.2f}")
    add("R_p [R_earth]", f"{ref.pl_rade:.3g}", pp("rp_earth"), q(k * Rs * RS_RE),
        f"sqrt(depth)*R*_TOI = {rp_depth:.3g}")
    add("a [AU]", "--", pp("a_au"), q(a_rs * Rs * RS_AU))
    add("a/R*", "--", pp("a_r_star"), q(a_rs))
    add("T_eq [K] (A_B=0, full redistribution)", f"{ref.pl_eqt:.4g}", pp("t_eq"), q(Ts * np.sqrt(1 / (2 * a_rs))))
    add("M_p, rho_p, K", "N/A", "N/A", "N/A", "no RV data in project")

df = pd.DataFrame(rows)
out = ROOT / "audit" / "results" / "04_benchmark.csv"
df.to_csv(out, index=False)
with pd.option_context("display.width", 250, "display.max_colwidth", 60):
    print(df.to_string(index=False))
