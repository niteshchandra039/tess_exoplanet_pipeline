#!/usr/bin/env python3
"""
collect_results.py -- Build the pilot-sample results tables used in the
MNRAS manuscript (manuscript/main.tex) directly from pipeline outputs.

Reads every ``TIC */TIC*_metadata.json`` under an output directory, cross-
matches it with the TFOPWG APC list, applies the vetting/quality flags
described in Section 3.8 of the manuscript, and writes:

    <outdir>/pilot_results.csv        full machine-readable table
    <outdir>/table_parameters.tex     Table 2 (fitted + derived parameters)
    <outdir>/table_diagnostics.tex    Table 3 (sampler diagnostics, run time)
    <outdir>/summary.txt              numbers quoted in the text

Usage
-----
    python scripts/collect_results.py \
        --run-dir runs/pilot_v1 \
        --apc apc_list/APC_list.csv \
        --logs runs/pilot_v1/logs/run_multi_APC_*.out \
        --outdir manuscript/tables
"""

from __future__ import annotations

import argparse
import glob
import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd

RHAT_MAX = 1.01
ESS_MIN = 400
RP_MAX_PLANET = 25.0  # R_earth; ~2.2 R_Jup, above any known inflated hot Jupiter
# stellar-parameter sources that mean "filled by a scaling relation", not measured (v1)
INVENTED_SOURCE_PATTERN = r"torres|scaling|fallback|derived \(teff"


def _strip_det(d: dict) -> dict:
    return {k: v for k, v in d.items() if not isinstance(v, (list, dict))}


def parse_logs(paths: list[str]) -> dict[int, dict[str, float]]:
    """Extract per-target stage wall-clock times from batch stdout logs."""
    out: dict[int, dict[str, float]] = {}
    for p in paths:
        tic, stage = None, None
        for line in Path(p).read_text(errors="ignore").splitlines():
            m = re.search(r"Running pipeline for TIC (\d+)", line)
            if m:
                tic = int(m.group(1))
                out.setdefault(tic, {})
                continue
            m = re.match(r"Step (\d+):", line)
            if m:
                stage = int(m.group(1))
                continue
            m = re.search(r"Completed in ([\d.]+) s", line)
            if m and tic is not None and stage is not None:
                out[tic][f"t_step{stage}"] = float(m.group(1))
                stage = None
                continue
            m = re.search(r"Total Runtime\s*:\s*([\d.]+) minutes", line)
            if m and tic is not None:
                out[tic]["t_total_min"] = float(m.group(1))
    return out


def _toi_str(x) -> str | None:
    try:
        return f"{float(x):.2f}"
    except (TypeError, ValueError):
        return None


def match_planet(m: dict, toi: str | None, period: float | None) -> tuple[int | None, str]:
    """Index of the fitted signal that is APC *toi* (audit SCI-002: never assume index 0).

    Order of evidence: TOI recorded by the vetting stage, TOI recorded on the detection,
    then (v1 outputs, which store no TOI) the unique fitted period within 1 per cent of the
    catalogue period. Returns (index, method); index is None if nothing matches.
    """
    planets = m.get("planets") or []
    for key, items in (("vetting", (m.get("vetting") or {}).get("planets") or []),
                       ("detection", (m.get("metadata") or {}).get("detections") or [])):
        field = "toi" if key == "vetting" else "catalogue_toi"
        hits = [i for i, it in enumerate(items) if isinstance(it, dict) and _toi_str(it.get(field)) == toi]
        if toi and len(hits) == 1 and hits[0] < len(planets):
            return hits[0], key
    if period and planets:
        hits = [i for i, p in enumerate(planets) if p.get("period") and abs(p["period"] / period - 1) < 0.01]
        if len(hits) == 1:
            return hits[0], "period"
    return None, "no_match"


def collect(run_dir: Path, apc_csv: Path, log_paths: list[str]) -> pd.DataFrame:
    apc = pd.read_csv(apc_csv)
    timings = parse_logs(log_paths)
    rows = []
    for d in sorted(run_dir.glob("TIC *")):
        tic = int(d.name.split()[-1])
        a = apc[apc.tid == tic]
        # one row per APC TOI on this host (TOI-2227.01 and .02 share a TIC)
        for _, a0 in (a.iterrows() if len(a) else [(None, None)]):
            rows.append(_collect_one(d, tic, a0, timings))
    return pd.DataFrame(rows)


def _collect_one(d: Path, tic: int, a0, timings: dict) -> dict:
    r: dict = {"tic": tic}
    if a0 is not None:
        r.update(
            toi=f"{a0.toi:.2f}",
            tmag=a0.st_tmag,
            P_toi=a0.pl_orbper,
            depth_toi_ppm=a0.pl_trandep,
            dur_toi_hr=a0.pl_trandurh,
            rp_toi=a0.pl_rade,
        )
    r.update(timings.get(tic, {}))
    meta = list(d.glob("*_metadata.json"))
    if not meta:
        r["status"] = "failed"
        return r
    m = json.loads(meta[0].read_text())
    planets = m.get("planets") or []
    ip, how = match_planet(m, r.get("toi"), None if a0 is None or pd.isna(a0.pl_orbper) else float(a0.pl_orbper))
    if ip is None and len(planets) == 1 and a0 is not None and pd.isna(a0.pl_orbper):
        ip, how = 0, "single_signal"  # APC without a catalogue period: the only signal fitted
    r["planet_index"], r["toi_match"], r["n_planets_fitted"] = ip, how, len(planets)
    if ip is None:
        r["status"] = "apc_not_matched"
        return r
    r["status"] = "ok"
    sectors = m["metadata"].get("sectors_used") or []
    r["sectors"] = f"{min(sectors)}-{max(sectors)}" if len(sectors) > 1 else str(sectors[0])
    r["n_sectors"] = len(sectors)
    dets = (m.get("metadata") or {}).get("detections") or []
    det_ip = dets[ip] if ip < len(dets) and isinstance(dets[ip], dict) else (m.get("detection") if ip == 0 else None)
    det = _strip_det(det_ip or {})
    r["tls_depth_ppm"] = 1e6 * det.get("depth", float("nan"))
    r["tls_dur_hr"] = det.get("duration_hr")
    r["tls_snr"] = det.get("snr")
    r["det_note"] = det.get("note")
    p = planets[ip]
    for k in ("rp_r_star", "b", "period", "t0", "rho_star", "a_r_star",
              "t14_hr", "rp_earth", "a_au", "t_eq"):
        r[k] = p.get(k)
        r[k + "_lo"] = p.get(k) - p.get(k + "_16") if p.get(k) is not None else None
        r[k + "_hi"] = p.get(k + "_84") - p.get(k) if p.get(k) is not None else None
    s = m["stellar"]
    for k in ("teff", "r_star", "r_star_err", "m_star", "m_star_err",
              "rho_star", "rho_star_err", "logg", "r_star_source", "m_star_source"):
        r["st_" + k] = s.get(k)
    # v2 products: vetting, Gaia, stellar quality, fit bookkeeping
    vet = (m.get("vetting") or {}).get("planets") or []
    if ip < len(vet):
        v0 = vet[ip]
        r["disposition"] = v0.get("disposition")
        r["disposition_reasons"] = "; ".join(v0.get("disposition_reasons") or [])
        r["vet_flags"] = ",".join(v0.get("flags") or [])
        r["p_grazing"] = v0.get("p_grazing")
        r["z_rho_v2"] = v0.get("z_rho")
        r["rho_test"] = v0.get("rho_test")
        r["odd_even_sigma"] = v0.get("odd_even_sigma")
        sec = v0.get("secondary") or {}
        r["sec_depth_ppm"] = sec.get("depth_ppm_phase05")
        r["sec_err_ppm"] = sec.get("depth_err_ppm")
        r["sec_max_planet_ppm"] = v0.get("max_planet_occultation_ppm")
        r["n_viable_blends"] = (v0.get("blend") or {}).get("n_viable_blends")
        r["depth_model_ppm"] = v0.get("depth_ppm")
        r["rp_earth_full"] = v0.get("rp_earth_full")
    g = m.get("gaia") or {}
    r["ruwe"] = g.get("ruwe")
    r["gaia_source_id"] = g.get("source_id")
    r["stellar_quality"] = (m.get("stellar") or {}).get("stellar_quality")
    fit = (m.get("metadata") or {}).get("fit") or {}
    r["pipeline"] = "v2" if fit else "v1"
    if fit:
        r["n_cadences_total"] = fit.get("n_cadences_total")

    dg = m.get("diagnostics") or {}
    rh = {k: v for k, v in (dg.get("rhat_dict") or {}).items() if not k.startswith("lc_pred")}
    es = {k: v for k, v in (dg.get("ess_dict") or {}).items() if not k.startswith("lc_pred")}
    r["rhat_max"] = max(rh.values()) if rh else None
    r["ess_min"] = min(es.values()) if es else None
    r["divergences"] = dg.get("divergences")
    try:
        z = np.load(d / "data_for_plots" / "lightcurve_model_data.npz")
        r["n_cadences"] = len(z[z.files[0]])
    except Exception:  # noqa: BLE001
        r["n_cadences"] = None
    return r


def classify(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    rho_prior_err = df.st_rho_star_err.fillna(0.1 * df.st_rho_star)
    df["rho_prior_err"] = rho_prior_err
    df["rho_ratio"] = df.rho_star / df.st_rho_star
    df["rho_z"] = (df.rho_star - df.st_rho_star) / rho_prior_err
    df["k2_ppm"] = 1e6 * df.rp_r_star ** 2

    def _cls(r):
        if r.status != "ok":
            return "F"  # failed run
        if (r.rhat_max or 9) > RHAT_MAX or (r.ess_min or 0) < ESS_MIN:
            return "N"  # not converged
        if r.b > 1.0 - r.rp_r_star:
            return "G"  # grazing / V-shaped posterior
        if r.rp_earth > RP_MAX_PLANET:
            return "L"  # radius too large to be planetary
        return "P"  # full, planet-like transit

    df["class"] = df.apply(_cls, axis=1)
    # Unified label used by the figures: v2 vetting disposition when available,
    # otherwise the v1 morphological class mapped onto the same names.
    v1_map = {"P": "PLANET-LIKE", "G": "V-SHAPED", "N": "UNDETERMINED", "L": "EB-LIKE", "F": None}
    if "disposition" not in df:
        df["disposition"] = None
    df["label"] = [d if isinstance(d, str) else v1_map.get(c) for d, c in zip(df["disposition"], df["class"])]
    df["rho_flag"] = (df["class"] == "P") & (df.rho_z.abs() > 3)
    # Audit SCI-003: v1 filled missing stellar masses/radii with scaling relations, and some
    # fits have divergent transitions. Such fits keep their morphological class (the v1
    # post-mortem tables stay reproducible) but are never "usable" as measurements.
    src = (df.get("st_r_star_source", pd.Series("", index=df.index)).fillna("").astype(str) + " "
           + df.get("st_m_star_source", pd.Series("", index=df.index)).fillna("").astype(str))
    df["st_invented"] = src.str.contains(INVENTED_SOURCE_PATTERN, case=False, regex=True)
    df["divergent"] = df.divergences.fillna(0) > 0
    df["usable"] = df["class"].isin(["P", "G", "L"]) & ~df.st_invented & ~df.divergent
    return df


def _pm(v, lo, hi, fmt):
    """Format v^{+hi}_{-lo}, adding decimals so the smaller error shows 2 significant figures."""
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "--"
    nd = int(fmt.strip(".f"))
    err = min(abs(lo), abs(hi))
    if err > 0:
        nd = min(max(nd, 1 - int(math.floor(math.log10(err)))), 5)
    f = f".{nd}f"
    return f"${v:{f}}^{{+{hi:{f}}}}_{{-{lo:{f}}}}$"


def write_tables(df: pd.DataFrame, outdir: Path) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    df.to_csv(outdir / "pilot_results.csv", index=False)

    order = {"P": 0, "G": 1, "N": 2, "L": 3, "F": 4}
    # Non-converged (N) posteriors are deliberately excluded from the parameter table.
    ok = df[(df.status == "ok") & (df["class"] != "N")].copy()
    ok["o"] = ok["class"].map(order)
    ok = ok.sort_values(["o", "toi"])

    lines = [
        r"\begin{table*}",
        r"\centering",
        r"\caption{Posterior medians and 68 per cent credible intervals for the pilot APC sample. "
        r"Class: P = full planet-like transit; G = grazing/V-shaped posterior ($b>1-R_p/R_\star$); "
        r"Non-converged fits (class N) are omitted. "
        r"$\rho_\star$ is the posterior stellar density; $z_\rho$ its offset from the TIC prior in units of the prior width "
        r"($^\dagger$: stellar mass, and for some hosts radius, from the v1 fallback scaling relations; "
        r"10 per cent density width assumed; parameters provisional). "
        r"Generated by \texttt{scripts/collect\_results.py}.}",
        r"\label{tab:params}",
        r"\footnotesize",
        r"\setlength{\tabcolsep}{2.5pt}",
        r"\begin{tabular}{llcccccccccc}",
        r"\hline",
        r"TOI & TIC & Cl. & $P$ (d) & $R_p/R_\star$ & $b$ & $T_{14}$ (h) & $\rho_\star$ (g\,cm$^{-3}$) & $z_\rho$ & $R_p$ ($R_\oplus$) & $T_{\rm eq}$ (K) & $R_p^{\rm TOI}$ ($R_\oplus$)\\",
        r"\hline",
    ]
    for _, r in ok.iterrows():
        rp_toi = "--" if pd.isna(r.rp_toi) else f"{r.rp_toi:.1f}"
        lines.append(
            f"{r.toi} & {r.tic} & {r['class']} & "
            f"{r.period:.5f} & "
            f"{_pm(r.rp_r_star, r.rp_r_star_lo, r.rp_r_star_hi, '.3f')} & "
            f"{_pm(r.b, r.b_lo, r.b_hi, '.2f')} & "
            f"{_pm(r.t14_hr, r.t14_hr_lo, r.t14_hr_hi, '.2f')} & "
            f"{_pm(r.rho_star, r.rho_star_lo, r.rho_star_hi, '.2f')} & "
            f"{r.rho_z:+.1f}{'$^\\dagger$' if pd.isna(r.st_rho_star_err) else ''} & "
            f"{_pm(r.rp_earth, r.rp_earth_lo, r.rp_earth_hi, '.1f')} & "
            f"{r.t_eq:.0f} & {rp_toi}\\\\"
        )
    lines += [r"\hline", r"\end{tabular}", r"\end{table*}"]
    (outdir / "table_parameters.tex").write_text("\n".join(lines) + "\n")

    lines = [
        r"\begin{table*}",
        r"\centering",
        r"\caption{Data volume, sampler diagnostics and wall-clock cost for every pilot target "
        r"(4 chains $\times$ 3000 draws after 3000 tuning steps, 16 CPU cores). "
        r"$\hat{R}_{\max}$ and ESS$_{\min}$ exclude per-cadence deterministic nodes. "
        r"Failed runs: OOM = out of memory while storing per-cadence deterministics; WT = 48-h wall-time limit; K = job terminated during sampling with no exit status logged; NM = run finished but no fitted signal matches this TOI.}",
        r"\label{tab:diag}",
        r"\begin{tabular}{llcrrrrrrl}",
        r"\hline",
        r"TOI & TIC & Sectors & $N_{\rm cad}$ & $T_{\rm mag}$ & $\hat{R}_{\max}$ & ESS$_{\min}$ & Div. & $t_{\rm MCMC}$ (h) & Class\\",
        r"\hline",
    ]
    fail_reason = {140760434: "F (OOM)", 158276040: "F (WT)", 29831208: "F (K)"}
    for _, r in df.sort_values("toi").iterrows():
        tm = r.get("t_step8")
        tm_s = "--" if pd.isna(tm) else f"{tm / 3600:.1f}"
        if r.status != "ok":
            lines.append(
                f"{r.toi} & {r.tic} & -- & -- & {r.tmag:.2f} & -- & -- & -- & -- & {'NM' if r.status == 'apc_not_matched' else fail_reason.get(r.tic, 'F')}\\\\"
            )
            continue
        lines.append(
            f"{r.toi} & {r.tic} & {r.sectors} & {int(r.n_cadences):d} & {r.tmag:.2f} & "
            f"{r.rhat_max:.3f} & {r.ess_min:.0f} & {int(r.divergences)} & {tm_s} & {r['class']}\\\\"
        )
    lines += [r"\hline", r"\end{tabular}", r"\end{table*}"]
    (outdir / "table_diagnostics.tex").write_text("\n".join(lines) + "\n")

    # Summary numbers quoted in the manuscript text
    ok = df[df.status == "ok"]
    t8 = ok.t_step8.dropna() / 3600
    tsearch = df.t_step7.dropna()
    conv_strict = ok[(ok.rhat_max <= RHAT_MAX) & (ok.ess_min >= ESS_MIN) & (ok.divergences == 0)]
    s = [
        f"targets attempted: {len(df)}",
        f"completed: {len(ok)}; failed: {(df.status != 'ok').sum()}",
        "class counts: " + ", ".join(f"{k}={v}" for k, v in df["class"].value_counts().items()),
        f"usable as measurements (converged, no divergences, measured stellar inputs): "
        f"{int(df['usable'].sum())}; invented stellar inputs: "
        + ", ".join(df.loc[df.st_invented, "toi"].astype(str)) + "; divergent: "
        + ", ".join(df.loc[df.divergent & (df.status == 'ok'), "toi"].astype(str)),
        f"strictly converged (Rhat<={RHAT_MAX}, ESS>={ESS_MIN}, 0 div): {len(conv_strict)}",
        f"with divergences: {(ok.divergences > 0).sum()}",
        f"MCMC wall-clock h: median {t8.median():.2f}, min {t8.min():.2f}, max {t8.max():.2f}, total {t8.sum():.1f}",
        f"MCMC fraction of total runtime: {(ok.t_step8 / (ok.t_total_min * 60)).median():.3f} (median)",
        f"TLS stage s: median {tsearch.median():.1f}, max {tsearch.max():.1f}",
        f"cadences: median {ok.n_cadences.median():.0f}, max {ok.n_cadences.max():.0f}",
        "rho_z (class P): " + ", ".join(
            f"{r.tic}:{r.rho_z:+.1f}" for _, r in df[df['class'] == 'P'].iterrows()
        ),
        "period offset vs TOI in posterior sigma: " + ", ".join(
            f"{r.tic}:{(r.period - r.P_toi) / (0.5 * (r.period_lo + r.period_hi)):+.1f}"
            for _, r in ok.iterrows()
        ),
    ]
    (outdir / "summary.txt").write_text("\n".join(s) + "\n")
    print("\n".join(s))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", default="runs/pilot_v1")
    ap.add_argument("--apc", default="apc_list/APC_list.csv")
    ap.add_argument("--logs", nargs="*", default=sorted(glob.glob("runs/pilot_v1/logs/run_multi_APC_*.out")))
    ap.add_argument("--outdir", default="manuscript/tables")
    a = ap.parse_args()
    df = classify(collect(Path(a.run_dir), Path(a.apc), a.logs))
    write_tables(df, Path(a.outdir))


if __name__ == "__main__":
    main()
