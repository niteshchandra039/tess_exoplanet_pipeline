#!/usr/bin/env python3
"""
make_paper_figures.py — Figures for manuscript/main.tex, in the shared MNRAS style
(src/tess_pipeline/visualization/style.py).

Reads the APC list, ``manuscript/tables/pilot_results.csv`` (from
scripts/collect_results.py) and each target's ``data_for_plots`` products.
Works with v1 (pilot) and v2 run directories.

    python scripts/collect_results.py --run-dir <run>
    python scripts/make_paper_figures.py --run-dir <run>
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from tess_pipeline.visualization.style import (  # noqa: E402
    DISPOSITION_STYLE,
    PALETTE,
    bin_series,
    binned_points,
    figsize,
    mnras_style,
    panel_label,
    raw_points,
    save,
)

mnras_style()
ORDER = ["PLANET-LIKE", "V-SHAPED", "BLEND-POSSIBLE", "EB-LIKE", "UNDETERMINED"]


def _style(label: str) -> dict:
    return DISPOSITION_STYLE.get(label, DISPOSITION_STYLE["UNDETERMINED"])


def label_points(ax, xs, ys, labels, *, min_sep=0.07, fontsize=5.2) -> None:
    """Label points in log-log axes, staggering labels whose points are close.

    Points closer than *min_sep* dex get labels alternately above-right and
    below-right, at increasing offsets, so labels never sit on each other.
    """
    pts = sorted(zip(np.log10(xs), np.log10(ys), labels))
    placed: list[tuple[float, float]] = []
    for lx, ly, lab in pts:
        crowd = sum(1 for px, py in placed if abs(px - lx) < 2 * min_sep and abs(py - ly) < min_sep)
        dy = (4 + 6 * (crowd // 2)) * (1 if crowd % 2 == 0 else -1)
        ax.annotate(lab, (10**lx, 10**ly), xytext=(3, dy), textcoords="offset points", fontsize=fontsize,
                    color="#444444", va="center", zorder=5)
        placed.append((lx, ly))


# ── light-curve products (v1 and v2 layouts) ────────────────────────────────

def load_fold(run_dir: Path, tic: int):
    """Return (x_h, dflux_ppt, resid_ppt, grid_h, p02, p16, p50, p84, p97, P) or None."""
    f = run_dir / f"TIC {tic}" / "data_for_plots" / "lightcurve_model_data.npz"
    if not f.exists():
        return None
    z = np.load(f, allow_pickle=True)

    def ppt(a):
        return (np.asarray(a) - 1.0) * 1e3

    if "fit_detrended_flux" in z.files:                       # v2
        t, y = z["fit_time"], z["fit_detrended_flux"]
        model = z["fit_light_curve_p0"]
        P, t0 = float(z["period_med_p0"]), float(z["epoch_med_p0"])
        grid = z["phase_grid_p0"] * 24
        bands = [z[f"pred_{q}_p0"] for q in ("02", "16", "50", "84", "97")]
        x = ((t - t0 + 0.5 * P) % P - 0.5 * P) * 24.0
    else:                                                      # v1 (68 per cent band only)
        t, y = z["time"], z["flux"] - z["gp_model"]
        P, t0 = float(z["period_med_p0"]), float(z["epoch_med_p0"])
        grid = np.linspace(-0.3, 0.3, 200) * 24
        b16, b50, b84 = z["pred_16_p0"], z["pred_50_p0"], z["pred_84_p0"]
        bands = [b16, b16, b50, b84, b84]
        x = ((t - t0 + 0.5 * P) % P - 0.5 * P) * 24.0
        model = np.interp(x, grid, b50)
    return (x, ppt(y), ppt(y) - ppt(model), grid, *[ppt(b) for b in bands], P)


def gallery(df: pd.DataFrame, run_dir: Path, labels: tuple[str, ...], out: Path, ncol: int) -> None:
    sel = df[df["label"].isin(labels) & (df.status == "ok")].sort_values(["label", "toi"])
    n = len(sel)
    if n == 0:
        return
    nrow = int(np.ceil(n / ncol))
    fig = plt.figure(figsize=(figsize("page")[0], 1.75 * nrow))
    outer = fig.add_gridspec(nrow, ncol, hspace=0.30, wspace=0.30)
    for k, (_, r) in enumerate(sel.iterrows()):
        data = load_fold(run_dir, int(r.tic))
        if data is None:
            continue
        x, y, res, grid, p02, p16, p50, p84, p97, P = data
        col = _style(r.label)["color"]
        inner = outer[k // ncol, k % ncol].subgridspec(2, 1, height_ratios=[3, 1], hspace=0)
        ax, axr = fig.add_subplot(inner[0]), fig.add_subplot(inner[1])
        t14 = float(r.t14_hr) if np.isfinite(r.t14_hr) else 3.0
        half = 1.5 * t14
        w = np.abs(x) < half
        bw = max(t14 / 15, 5 / 60)
        raw_points(ax, x[w], y[w])
        g = np.abs(grid) < half
        ax.fill_between(grid[g], p02[g], p97[g], color=col, alpha=0.15, lw=0, zorder=2)
        ax.fill_between(grid[g], p16[g], p84[g], color=col, alpha=0.35, lw=0, zorder=3)
        ax.plot(grid[g], p50[g], color=col, lw=0.9, zorder=5)
        xb, yb, eb = bin_series(x[w], y[w], bw)
        binned_points(ax, xb, yb, eb, ms=1.8)
        lo = min(np.nanmin(p02[g]), np.nanmin(yb - eb))
        pad = 0.22 * abs(lo) + 3 * np.nanmedian(eb)
        ax.set_ylim(lo - pad, pad)
        ax.set_xlim(-half, half)
        ax.tick_params(labelbottom=False)
        ax.text(0.04, 0.07, f"TOI-{r.toi}\n$P$ = {P:.4f} d", transform=ax.transAxes, fontsize=6.5,
                va="bottom", bbox=dict(fc="white", ec="none", alpha=0.8, pad=0.8), zorder=6)
        raw_points(axr, x[w], res[w])
        xr, yr, er = bin_series(x[w], res[w], bw)
        binned_points(axr, xr, yr, er, ms=1.5)
        axr.axhline(0, color=col, lw=0.7, zorder=3)
        s_r = max(4 * np.nanstd(yr), 4 * np.nanmedian(er), 0.05 * pad)
        axr.set_ylim(-s_r, s_r)
        axr.set_xlim(-half, half)
        if k % ncol == 0:
            ax.set_ylabel(r"$\Delta F$ (ppt)")
            axr.set_ylabel("res.")
        if k + ncol >= n:
            axr.set_xlabel("Time from mid-transit (h)")
    save(fig, out, formats=("pdf",))


# ── sample-level figures ────────────────────────────────────────────────────

def sample_overview(apc: pd.DataFrame, df: pd.DataFrame, out: Path) -> None:
    fig, (a, b) = plt.subplots(1, 2, figsize=figsize("page", 0.36),
                               gridspec_kw={"width_ratios": [1.35, 1], "wspace": 0.28})
    a.plot(apc.pl_orbper, apc.pl_trandep, "o", ms=2.2, mew=0, color=PALETTE["grey"], alpha=0.8,
           label=f"All APCs ($N$ = {len(apc)})", rasterized=True)
    for lab in ORDER:
        s = df[(df["label"] == lab) & (df.status == "ok")]
        if len(s):
            st = _style(lab)
            a.plot(s.P_toi, s.depth_toi_ppm, st["marker"], ms=3.6, color=st["color"],
                   mew=0.9 if st["marker"] == "x" else 0, label=st["label"], zorder=4)
    f = df[df.status != "ok"]
    if len(f):
        a.plot(f.P_toi, f.depth_toi_ppm, "o", ms=3.6, mfc="none", mec=PALETTE["ink"], mew=0.7,
               label="Run failed", zorder=4)
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlabel("Orbital period (d)")
    a.set_ylabel("TOI transit depth (ppm)")
    a.legend(loc="upper left", fontsize=6.3)
    panel_label(a, "(a)", loc="lower right")

    bins = np.arange(4, 16.5, 0.5)
    b.hist(apc.st_tmag.dropna(), bins=bins, density=True, histtype="stepfilled",
           color=PALETTE["lightgrey"], edgecolor=PALETTE["grey"], lw=0.6, label=f"All APCs ({len(apc)})")
    b.hist(df.tmag.dropna(), bins=bins, density=True, histtype="step", color=PALETTE["blue"], lw=1.0,
           label=f"Pilot ({df.tmag.notna().sum()})")
    b.set_xlabel(r"$T_{\rm mag}$")
    b.set_ylabel("Probability density")
    b.legend(loc="upper left")
    panel_label(b, "(b)", loc="upper right")
    save(fig, out, formats=("pdf",))


def _planet_rows(df: pd.DataFrame) -> pd.DataFrame:
    return df[(df.status == "ok") & df.label.isin(ORDER[:4])]


def rp_period(df: pd.DataFrame, out: Path) -> None:
    fig, ax = plt.subplots(figsize=figsize("column", 0.82))
    p = np.logspace(np.log10(0.4), 2.1, 300)
    up = 10 ** (-0.33 * np.log10(p) + 1.17)
    lo = 10 ** (0.68 * np.log10(p))
    ax.fill_between(p, lo, up, where=up > lo, color=PALETTE["lightgrey"], lw=0, zorder=0)
    ax.text(0.47, 2.0, "Neptune\ndesert", fontsize=6.3, color="#777777", va="bottom")
    ok = _planet_rows(df)
    for _, r in ok.iterrows():
        if np.isfinite(r.rp_toi):
            ax.plot([r.period, r.period], [r.rp_toi, r.rp_earth], color=PALETTE["grey"], lw=0.5, zorder=1)
    ax.plot(ok.period, ok.rp_toi, "_", ms=5, mew=0.8, color="#8C8C8C", zorder=2, label="TOI catalogue")
    for lab in ORDER[:4]:
        s = ok[ok.label == lab]
        if len(s):
            st = _style(lab)
            ax.errorbar(s.period, s.rp_earth, yerr=[s.rp_earth_lo, s.rp_earth_hi], fmt=st["marker"],
                        ms=3.4, color=st["color"], mew=0, elinewidth=0.6, label=st["label"], zorder=4)
    label_points(ax, ok.period.values, ok.rp_earth.values, [t.split(".")[0] for t in ok.toi])
    ax.axhline(25, color=PALETTE["neutral"], lw=0.6, ls=(0, (3, 2)))
    ax.text(110, 27, r"25 $R_\oplus$", fontsize=6, color=PALETTE["neutral"], ha="right", va="bottom")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.4, 120)
    ax.set_ylim(1.5, 600)
    ax.set_xlabel("Orbital period (d)")
    ax.set_ylabel(r"$R_p$ ($R_\oplus$)")
    ax.legend(loc="upper left", fontsize=6.3)
    save(fig, out, formats=("pdf",))


def density(df: pd.DataFrame, out: Path) -> None:
    fig, ax = plt.subplots(figsize=figsize("column", 0.9))
    x = np.logspace(-2.5, 1.2, 50)
    ax.fill_between(x, x / 3, 3 * x, color=PALETTE["lightgrey"], lw=0, zorder=0)
    ax.plot(x, x, color=PALETTE["neutral"], lw=0.6, zorder=1)
    ok = _planet_rows(df)
    for lab in ORDER[:4]:
        s = ok[ok.label == lab]
        if len(s):
            st = _style(lab)
            ax.errorbar(s.st_rho_star, s.rho_star, xerr=s.rho_prior_err, yerr=[s.rho_star_lo, s.rho_star_hi],
                        fmt=st["marker"], ms=3.4, color=st["color"], mew=0, elinewidth=0.6,
                        label=st["label"], zorder=4)
    label_points(ax, ok.st_rho_star.values, ok.rho_star.values, [t.split(".")[0] for t in ok.toi], min_sep=0.06)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.008, 5)
    ax.set_ylim(0.008, 5)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$\rho_\star$, stellar prior (g cm$^{-3}$)")
    ax.set_ylabel(r"$\rho_\star$, transit fit (g cm$^{-3}$)")
    ax.legend(loc="upper left", fontsize=6.3)
    save(fig, out, formats=("pdf",))


def runtime(df: pd.DataFrame, out: Path) -> None:
    fig, ax = plt.subplots(figsize=figsize("column", 0.72))
    for lab in ORDER:
        s = df[(df.label == lab) & df.t_step8.notna()]
        if len(s):
            st = _style(lab)
            ax.scatter(s.n_cadences, s.t_step8 / 3600, s=10 + 1.5 * s.divergences.fillna(0).clip(0, 60),
                       marker=st["marker"], color=st["color"], lw=0.8 if st["marker"] == "x" else 0,
                       label=st["label"], zorder=3)
    ax.axhline(48, color=PALETTE["neutral"], lw=0.6, ls=(0, (3, 2)))
    ax.text(1.1e4, 55, "48-h queue limit", fontsize=6, color=PALETTE["neutral"])
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(0.3, 150)
    ax.set_xlabel(r"Cadences in the likelihood, $N_{\rm cad}$")
    ax.set_ylabel("NUTS wall-clock time (h)")
    n_f = int((df.status != "ok").sum())
    ax.legend(loc="lower right", fontsize=6.3, title=f"{n_f} runs failed (memory / time)",
              title_fontsize=6)
    save(fig, out, formats=("pdf",))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", default="output_bayesian_sector_longest_3000_draws_4_chains")
    ap.add_argument("--table", default="manuscript/tables/pilot_results.csv")
    ap.add_argument("--apc", default="apc_list/APC_list.csv")
    ap.add_argument("--outdir", default="manuscript/figures")
    a = ap.parse_args()
    out = Path(a.outdir)
    df = pd.read_csv(a.table, dtype={"toi": str})
    apc = pd.read_csv(a.apc)
    run = Path(a.run_dir)
    sample_overview(apc, df, out / "fig_sample")
    gallery(df, run, ("PLANET-LIKE",), out / "fig_phase_fullTransit", ncol=3)
    gallery(df, run, ("V-SHAPED", "EB-LIKE", "BLEND-POSSIBLE"), out / "fig_phase_grazing", ncol=4)
    rp_period(df, out / "fig_rp_period")
    density(df, out / "fig_density")
    runtime(df, out / "fig_runtime")
    print("wrote", sorted(p.name for p in out.glob("*.pdf")))


if __name__ == "__main__":
    main()
