"""
visualization/publication.py — Per-target figures from the v2 fit products.

Every function takes a :class:`~tess_pipeline.results.PipelineResults` and
returns a Matplotlib figure drawn in the MNRAS style (``style.py``):

* :func:`plot_transit_fit`      phase-folded detrended data, posterior model
                                with 68/95 per cent bands, residuals panel
* :func:`plot_lightcurve_model` PDCSAP flux per sector with the transit+GP
                                model in the fitted windows
* :func:`plot_vetting`          odd/even transits, secondary-eclipse phase,
                                Gaia neighbours (blend test)
* :func:`plot_corner`           posterior of the physical parameters
"""

from __future__ import annotations

from typing import Any

import matplotlib.pyplot as plt
import numpy as np

from tess_pipeline.visualization.style import (
    PALETTE,
    binned_points,
    bin_series,
    figsize,
    mnras_context,
    panel_label,
    raw_points,
)


def _title(results: Any, i: int | None = None) -> str:
    tic = results.target.get("tic_id", "?")
    dets = results.metadata.get("detections", [])
    toi = None
    if i is not None and i < len(dets):
        toi = dets[i].get("catalogue_toi")
    return f"TOI-{toi}" if toi else f"TIC {tic}"


def _fold_hours(t: np.ndarray, period: float, t0: float) -> np.ndarray:
    return ((t - t0 + 0.5 * period) % period - 0.5 * period) * 24.0


def plot_transit_fit(results: Any, planet: int = 0) -> Any:
    """Phase-folded transit with posterior model and residuals (one column)."""
    m = results.model
    pl = results.planets[planet]
    P, t0, t14_h = pl["period"], pl["t0"], pl.get("t14_hr") or 3.0

    t = np.asarray(m["time"])
    y = np.asarray(m["detrended_flux"], float).copy()
    for j in range(len(results.planets)):          # remove the other planets
        if j != planet and f"light_curve_p{j}" in m:
            y -= np.asarray(m[f"light_curve_p{j}"]) - 1.0
    x = _fold_hours(t, P, t0)
    model_i = np.asarray(m[f"light_curve_p{planet}"])
    resid = y - model_i
    half = 1.5 * t14_h
    w = np.abs(x) < half

    grid_h = np.asarray(m[f"phase_grid_p{planet}"]) * 24.0
    ppt = lambda a: (np.asarray(a) - 1.0) * 1e3  # noqa: E731
    bw = max(t14_h / 15.0, 5.0 / 60.0)

    with mnras_context():
        fig, (ax, axr) = plt.subplots(2, 1, figsize=figsize("column", 0.95), sharex=True,
                                      gridspec_kw={"height_ratios": [3, 1], "hspace": 0.0})
        raw_points(ax, x[w], ppt(y[w]))
        xb, yb, eb = bin_series(x[w], ppt(y[w]), bw)
        ax.fill_between(grid_h, ppt(m[f"pred_02_p{planet}"]), ppt(m[f"pred_97_p{planet}"]),
                        color=PALETTE["blue"], alpha=0.15, lw=0, zorder=2)
        ax.fill_between(grid_h, ppt(m[f"pred_16_p{planet}"]), ppt(m[f"pred_84_p{planet}"]),
                        color=PALETTE["blue"], alpha=0.35, lw=0, zorder=3)
        ax.plot(grid_h, ppt(m[f"pred_50_p{planet}"]), color=PALETTE["blue"], lw=1.0, zorder=5)
        binned_points(ax, xb, yb, eb)
        ax.set_ylabel(r"$\Delta F$ (ppt)")
        lo = np.nanmin(ppt(m[f"pred_02_p{planet}"]))
        sc = np.nanstd(ppt(y[w]))
        ax.set_ylim(lo - 2.5 * max(sc, 0.05 * abs(lo)), 3.0 * sc)

        rp = pl.get("rp_earth")
        txt = [_title(results, planet), rf"$P = {P:.5f}$ d"]
        if rp is not None and np.isfinite(rp):
            txt.append(rf"$R_p = {rp:.1f}^{{+{pl['rp_earth_84'] - rp:.1f}}}_{{-{rp - pl['rp_earth_16']:.1f}}}\,R_\oplus$")
        txt.append(rf"$b = {pl['b']:.2f}$, Pr(graz.) $= {pl.get('p_grazing', float('nan')):.2f}$")
        ax.text(0.97, 0.06, "\n".join(txt), transform=ax.transAxes, ha="right", va="bottom", fontsize=6.5,
                linespacing=1.25)

        raw_points(axr, x[w], 1e3 * resid[w])
        xr, yr, er = bin_series(x[w], 1e3 * resid[w], bw)
        binned_points(axr, xr, yr, er)
        axr.axhline(0, color=PALETTE["blue"], lw=0.8, zorder=3)
        s_r = np.nanstd(1e3 * resid[w])
        axr.set_ylim(-3 * s_r, 3 * s_r)
        axr.set_ylabel("Resid.")
        axr.set_xlabel("Time from mid-transit (h)")
        axr.set_xlim(-half, half)
        fig.align_ylabels([ax, axr])
    return fig


def plot_lightcurve_model(results: Any, max_sectors: int = 6) -> Any:
    """PDCSAP flux of each sector with the model inside the fit windows (full page)."""
    coll = results.lightcurve_collection
    m = results.model
    sectors = m.get("sectors", [])
    t_fit = np.asarray(m["time"])
    sidx = np.asarray(m["sector_index"])
    n = min(len(sectors), max_sectors)
    with mnras_context():
        fig, axes = plt.subplots(n, 1, figsize=(figsize("page")[0], 1.05 * n + 0.3), squeeze=False)
        for k in range(n):
            ax = axes[k, 0]
            lc = next((c for c in (coll or []) if int(c.meta.get("SECTOR", -1)) == sectors[k]), None)
            sel = sidx == k
            if lc is not None:
                tt = np.asarray(lc.time.value)
                ff = np.asarray(lc.flux.value, float)
                good = np.isfinite(tt) & np.isfinite(ff)
                med = np.nanmedian(ff[good])
                raw_points(ax, tt[good], 1e3 * (ff[good] / med - 1.0), ms=0.6)
            ax.plot(t_fit[sel], 1e3 * (np.asarray(m["flux_model"])[sel] - 1.0), ".", ms=0.8,
                    color=PALETTE["blue"], rasterized=True, zorder=3)
            ax.text(0.005, 0.92, f"Sector {sectors[k]}", transform=ax.transAxes, ha="left", va="top",
                    fontsize=7)
            ax.set_ylabel(r"$\Delta F$ (ppt)")
            for i, pl in enumerate(results.planets):
                if lc is None:
                    continue
                tts = pl["t0"] + pl["period"] * np.arange(np.ceil((tt.min() - pl["t0"]) / pl["period"]),
                                                          np.floor((tt.max() - pl["t0"]) / pl["period"]) + 1)
                ax.plot(tts, np.full_like(tts, ax.get_ylim()[1] * 0.92), "v", ms=2.5,
                        color=PALETTE["red"] if i else PALETTE["ink"], zorder=5)
        axes[-1, 0].set_xlabel(r"Time (BTJD = BJD$_{\rm TDB}-2\,457\,000$)")
        fig.tight_layout(h_pad=0.3)
    return fig


def plot_vetting(results: Any, planet: int = 0) -> Any:
    """(a) odd vs even transits, (b) secondary-eclipse phase, (c) Gaia neighbours."""
    v = (results.vetting or {}).get("planets", [{}])[planet] if results.vetting else {}
    m = results.model
    pl = results.planets[planet]
    P, t0, t14_h = pl["period"], pl["t0"], pl.get("t14_hr") or 3.0

    with mnras_context():
        fig, axs = plt.subplots(1, 3, figsize=figsize("page", 0.30))
        # (a) odd/even
        ax = axs[0]
        t = np.asarray(m["time"])
        y = np.asarray(m["detrended_flux"])
        x = _fold_hours(t, P, t0)
        n = np.round((t - t0) / P).astype(int)
        half = 1.5 * t14_h
        bw = max(t14_h / 12.0, 5.0 / 60.0)
        for par, col, lab, mk in ((1, PALETTE["blue"], "odd", "o"), (0, PALETTE["red"], "even", "s")):
            s = (np.mod(n, 2) == par) & (np.abs(x) < half)
            xb, yb, eb = bin_series(x[s], 1e3 * (y[s] - 1.0), bw)
            ax.errorbar(xb, yb, eb, fmt=mk, ms=2.2, color=col, mew=0, elinewidth=0.6, label=lab)
        g = np.asarray(m[f"phase_grid_p{planet}"]) * 24.0
        ax.plot(g, 1e3 * (np.asarray(m[f"pred_50_p{planet}"]) - 1), color=PALETTE["ink"], lw=0.7, zorder=0)
        ax.set_xlim(-half, half)
        ax.set_xlabel("Time from mid-transit (h)")
        ax.set_ylabel(r"$\Delta F$ (ppt)")
        oe = v.get("odd_even_sigma")
        ax.legend(loc="lower left", title=None if oe is None else f"$\\Delta$ = {oe:.1f}$\\sigma$",
                  title_fontsize=6.5)
        panel_label(ax, "(a)", loc="upper right")

        # (b) secondary eclipse
        ax = axs[1]
        lc = results.lightcurve
        if lc is not None:
            ph = ((lc.time.value - t0) / P) % 1.0
            f = np.asarray(lc.flux.value, float)
            keep = np.abs(((lc.time.value - t0 + 0.5 * P) % P) - 0.5 * P) > 0.75 * t14_h / 24
            xb, yb, eb = bin_series(ph[keep], 1e6 * (f[keep] - np.nanmedian(f[keep])), max(t14_h / 24 / P / 2, 0.005))
            ax.errorbar(xb, yb, eb, fmt="o", ms=1.6, color=PALETTE["ink"], mew=0, elinewidth=0.5)
        ax.axvspan(0.5 - 0.5 * t14_h / 24 / P, 0.5 + 0.5 * t14_h / 24 / P, color=PALETTE["lightgrey"], lw=0, zorder=0)
        mx = v.get("max_planet_occultation_ppm")
        if mx:
            ax.axhline(-mx, color=PALETTE["red"], lw=0.8, ls="--", label="max. planetary")
            ax.legend(loc="lower left")
        sec = v.get("secondary") or {}
        if sec.get("depth_ppm_phase05") is not None:
            ax.text(0.97, 0.95, f"$\\delta_{{0.5}}$ = {sec['depth_ppm_phase05']:.0f} $\\pm$ {sec['depth_err_ppm']:.0f} ppm",
                    transform=ax.transAxes, ha="right", va="top", fontsize=6.5)
        ax.set_xlim(0.15, 0.85)
        ax.set_xlabel("Orbital phase")
        ax.set_ylabel(r"$\Delta F$ (ppm)")
        panel_label(ax, "(b)", loc="upper left")

        # (c) Gaia neighbours
        ax = axs[2]
        gaia = getattr(results, "gaia", {}) or {}
        blend = v.get("blend") or {}
        viable = {b["source_id"] for b in blend.get("viable_blends", [])}
        ra0, dec0 = gaia.get("ra"), gaia.get("dec")
        ax.plot(0, 0, "*", ms=8, color=PALETTE["ink"], zorder=5)
        for nb in gaia.get("neighbours", []):
            if nb.get("delta_tmag") is None or nb.get("ra") is None or ra0 is None:
                continue
            dx = (nb["ra"] - ra0) * np.cos(np.deg2rad(dec0)) * 3600.0   # east positive
            dy = (nb["dec"] - dec0) * 3600.0
            size = float(np.clip(8.0 - 1.2 * nb["delta_tmag"], 1.0, 9.0))
            viable_nb = nb["source_id"] in viable
            ax.plot(dx, dy, "^" if viable_nb else "o", ms=size, mew=0, alpha=0.9,
                    color=PALETTE["teal"] if viable_nb else PALETTE["grey"])
        for rr, ls in ((21, ":"), (42, "--"), (63, ":")):
            ax.add_patch(plt.Circle((0, 0), rr, fill=False, lw=0.5, ls=ls, color=PALETTE["neutral"]))
        ax.set_xlim(66, -66)  # east to the left, as on the sky
        ax.set_ylim(-66, 66)
        ax.set_aspect("equal")
        ax.set_xlabel(r"$\Delta\alpha\cos\delta$ (arcsec)")
        ax.set_ylabel(r"$\Delta\delta$ (arcsec)")
        nv = blend.get("n_viable_blends")
        lines = [f"viable blends: {nv if nv is not None else '–'}"]
        if gaia.get("ruwe") is not None:
            lines.append(f"RUWE = {gaia['ruwe']:.2f}")
        ax.text(0.03, 0.03, "\n".join(lines), transform=ax.transAxes, fontsize=6.5, va="bottom")
        panel_label(ax, "(c)", loc="upper left")
        fig.tight_layout(w_pad=0.8)
    return fig


def plot_corner(results: Any, planet: int = 0) -> Any:
    """Corner plot of k, b, T14, ρ★ and R_p."""
    import corner

    post = results.posterior.posterior
    npl = len(results.planets)

    def get(name):
        a = np.asarray(post[name].values)
        return a[..., planet].ravel() if a.ndim == 3 else a.ravel()

    cols, labels = [], []
    for name, lab, scale in (("rp_r_star", r"$R_p/R_\star$", 1), ("b", "$b$", 1),
                             ("t14", r"$T_{14}$ (h)", 24), ("rho_star", r"$\rho_\star$ (g cm$^{-3}$)", 1)):
        if name in post and (npl == 1 or name != "t14"):
            cols.append(get(name) * scale)
            labels.append(lab)
    data = np.vstack(cols).T
    with mnras_context():
        fig = plt.figure(figsize=figsize("column", 1.0))
        corner.corner(data, labels=labels, fig=fig, color=PALETTE["blue"], bins=30, smooth=1.0,
                      plot_datapoints=False, fill_contours=True, levels=(0.393, 0.865),
                      label_kwargs={"fontsize": 7}, hist_kwargs={"lw": 0.8},
                      contour_kwargs={"linewidths": 0.6}, max_n_ticks=3, labelpad=0.08)
        for ax in fig.axes:
            ax.tick_params(labelsize=6, direction="in")
    return fig
