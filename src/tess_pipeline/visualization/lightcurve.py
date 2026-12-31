"""
visualization/lightcurve.py — Light-curve overview figures (MNRAS style, printed size).

* ``plot_raw_lightcurve``: per-sector PDCSAP flux with the Savitzky–Golay trend that the
  TLS search divides out, and the transit times of every catalogue/detected signal.
* ``plot_flattened_lightcurve``: the detrended light curve that TLS searches.
* ``plot_sector_detrending``: one sector, before/after detrending (preprocessing check).

Conventions: relative flux in parts per thousand (ppt) about each sector's median; raw
2-min cadences in light grey (rasterised), 30-min bins in black; one panel per TESS sector
(sector boundaries from the per-sector light curves, not from gaps); a common, robust
y-range so sectors can be compared; downward triangles mark predicted transits.
"""

from __future__ import annotations

from typing import Any

import matplotlib.pyplot as plt
import numpy as np

from tess_pipeline.visualization.style import (
    CATEGORICAL,
    PAGE_IN,
    PALETTE,
    bin_series,
    mnras_context,
    raw_points,
)

BIN_MIN = 30.0                    # bin width of the black points [min]
PANEL_H = 0.95                    # height per row of panels [in]


# ── inputs gathered from a PipelineResults ──────────────────────────────────────

def sector_ranges(results: Any) -> list[tuple[int | None, float, float]]:
    """(sector, t_min, t_max) of each loaded per-sector light curve, in time order."""
    out = []
    for lc in getattr(results, "lightcurve_collection", None) or []:
        try:
            t = np.asarray(lc.time.value, dtype=float)
            t = t[np.isfinite(t)]
            sec = lc.meta.get("SECTOR") if hasattr(lc, "meta") else None
            if t.size:
                out.append((int(sec) if sec is not None else None, float(t.min()), float(t.max())))
        except Exception:  # noqa: BLE001
            continue
    return sorted(out, key=lambda r: r[1])


def signal_list(results: Any) -> list[dict[str, Any]]:
    """Signals to mark: fitted/detected ones if available, else the catalogue ephemerides.

    Each entry has period, epoch (BTJD), duration_hr, label and a fixed colour.
    """
    meta = getattr(results, "metadata", {}) or {}
    src = meta.get("detections") or meta.get("catalogue_ephemerides") or []
    out = []
    for i, s in enumerate(src):
        if s.get("period") is None or s.get("epoch") is None:
            continue
        toi = s.get("catalogue_toi") or s.get("toi")
        disp = s.get("catalogue_tfopwg_disp") or s.get("tfopwg_disp")
        label = f"TOI-{toi}" if toi else f"Signal {i + 1}"
        if disp:
            label += f" ({disp})"
        out.append({"period": float(s["period"]), "epoch": float(s["epoch"]),
                    "duration_hr": s.get("duration_hr"), "label": label,
                    "color": CATEGORICAL[i % len(CATEGORICAL)],
                    "excluded": disp in ("FP", "FA")})
    return out


def target_label(tic_id: str, sectors_str: str = "") -> str:
    s = f"TIC {tic_id}" if tic_id and not str(tic_id).startswith("TIC") else str(tic_id)
    return f"{s}  ·  sectors {sectors_str}" if sectors_str else s


# ── helpers ─────────────────────────────────────────────────────────────────────

def _segments(t: np.ndarray, ranges: list[tuple[int | None, float, float]] | None,
              gap: float = 5.0) -> list[tuple[str, np.ndarray]]:
    """Boolean masks, one per sector (or per data stretch separated by > *gap* d)."""
    segs = []
    if ranges:
        for sec, lo, hi in ranges:
            m = (t >= lo - 1e-3) & (t <= hi + 1e-3)
            if m.sum() > 10:
                segs.append((f"S{sec}" if sec is not None else "", m))
        if segs:
            return segs
    order = np.argsort(t)
    breaks = np.where(np.diff(t[order]) > gap)[0]
    for k, idx in enumerate(np.split(order, breaks + 1)):
        m = np.zeros(t.size, bool)
        m[idx] = True
        segs.append(("", m))
    return segs


def _grid(n: int) -> tuple[int, int]:
    ncol = 1 if n <= 3 else (2 if n <= 8 else 3)
    return int(np.ceil(n / ncol)), ncol


def _ppt(f: np.ndarray) -> np.ndarray:
    med = np.nanmedian(f)
    return (f / med - 1.0) * 1e3


def _robust_limits(values: list[np.ndarray], lo: float = 0.2, hi: float = 99.8,
                   pad: float = 0.12) -> tuple[float, float]:
    v = np.concatenate([x[np.isfinite(x)] for x in values if x.size]) if values else np.array([0.0])
    a, b = np.percentile(v, [lo, hi]) if v.size else (-1.0, 1.0)
    span = max(b - a, 1e-3)
    return a - pad * span, b + pad * span


def _line_with_gaps(ax: Any, t: np.ndarray, y: np.ndarray, gap: float = 0.1, **kw: Any) -> None:
    o = np.argsort(t)
    t, y = t[o], y[o]
    cut = np.where(np.diff(t) > gap)[0] + 1
    t = np.insert(t, cut, np.nan)
    y = np.insert(y, cut, np.nan)
    ax.plot(t, y, **kw)


def _mark_transits(ax: Any, signals: list[dict[str, Any]] | None, t0: float, t1: float) -> None:
    """Downward triangles at the top of the axes at every predicted mid-transit."""
    import matplotlib.transforms as mtransforms

    trans = mtransforms.blended_transform_factory(ax.transData, ax.transAxes)
    for k, s in enumerate(signals or []):
        p, e = s["period"], s["epoch"]
        n0, n1 = int(np.ceil((t0 - e) / p)), int(np.floor((t1 - e) / p))
        if n1 < n0:
            continue
        tt = e + p * np.arange(n0, n1 + 1)
        y = 0.97 - 0.07 * k
        ax.plot(tt, np.full(tt.size, y), ls="none", marker="v", ms=2.6, mew=0,
                color=s["color"], alpha=0.5 if s.get("excluded") else 1.0, transform=trans,
                zorder=6, clip_on=False)


def _match(t_a: np.ndarray, t_b: np.ndarray, tol: float = 1e-5) -> tuple[np.ndarray, np.ndarray]:
    """Indices (ia, ib) of cadences present in both time arrays."""
    ob = np.argsort(t_b)
    tb = t_b[ob]
    j = np.clip(np.searchsorted(tb, t_a), 1, len(tb) - 1)
    j = np.where(np.abs(tb[j - 1] - t_a) < np.abs(tb[j] - t_a), j - 1, j)
    ok = np.abs(tb[j] - t_a) < tol
    return np.where(ok)[0], ob[j[ok]]


def _legend(fig: Any, handles: list[Any], ncol: int) -> None:
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=ncol,
               frameon=False, handlelength=1.5, columnspacing=1.2)


def _lightcurve_grid(t: np.ndarray, f_ppt: np.ndarray, *, trend_ppt: np.ndarray | None,
                     ranges: Any, signals: Any, title: str, ylabel: str) -> Any:
    from matplotlib.lines import Line2D

    segs = _segments(t, ranges)
    nrow, ncol = _grid(len(segs))
    fig, axes = plt.subplots(nrow, ncol, figsize=(PAGE_IN, PANEL_H * nrow + 0.45),
                             squeeze=False, sharey=True)
    ylim = _robust_limits([f_ppt[m] for _, m in segs])
    for ax, (name, m) in zip(axes.flat, segs):
        tt, ff = t[m], f_ppt[m]
        raw_points(ax, tt, ff, ms=0.8)
        tb, fb, _ = bin_series(tt, ff, BIN_MIN / 1440.0, min_count=3)
        ax.plot(tb, fb, ls="none", marker="o", ms=1.1, mew=0, color=PALETTE["ink"], zorder=4,
                rasterized=True)
        if trend_ppt is not None:
            ok = m & np.isfinite(trend_ppt)
            if ok.any():
                _line_with_gaps(ax, t[ok], trend_ppt[ok], color=PALETTE["blue"], lw=0.9, zorder=5)
        ax.set_xlim(tt.min() - 0.3, tt.max() + 0.3)
        ax.set_ylim(*ylim)
        _mark_transits(ax, signals, tt.min(), tt.max())
        if name:
            ax.text(0.015, 0.06, name, transform=ax.transAxes, ha="left", va="bottom", fontsize=7,
                    bbox=dict(fc="white", ec="none", pad=0.6, alpha=0.8), zorder=7)
        n_out = int(np.sum((ff < ylim[0]) | (ff > ylim[1])))
        if n_out:
            ax.text(0.985, 0.06, f"{n_out} pts off scale", transform=ax.transAxes, ha="right",
                    va="bottom", fontsize=6, color=PALETTE["neutral"])
    for ax in axes.flat[len(segs):]:
        ax.set_visible(False)
    fig.supxlabel(r"Time [BTJD = BJD$_\mathrm{TDB} - 2457000$]", fontsize=8, y=0.005)
    fig.supylabel(ylabel, fontsize=8, x=0.005)

    handles = [Line2D([], [], ls="none", marker=".", ms=3, color=PALETTE["grey"], label="2-min cadence"),
               Line2D([], [], ls="none", marker="o", ms=2.5, color=PALETTE["ink"], label=f"{BIN_MIN:.0f}-min bins")]
    if trend_ppt is not None:
        handles.append(Line2D([], [], color=PALETTE["blue"], lw=1.0, label="Savitzky–Golay trend"))
    for s in signals or []:
        handles.append(Line2D([], [], ls="none", marker="v", ms=3.5, color=s["color"],
                              label=s["label"] + " transits"))
    _legend(fig, handles, ncol=min(len(handles), 4))
    fig.text(0.0, 1.0 + 0.32 / fig.get_size_inches()[1] + 0.02, title, fontsize=7, ha="left",
             va="bottom", color=PALETTE["neutral"])
    fig.subplots_adjust(hspace=0.28, wspace=0.08, left=0.075, right=0.995, top=0.985,
                        bottom=0.36 / fig.get_size_inches()[1] + 0.02)
    return fig


# ── public figures ──────────────────────────────────────────────────────────────

def plot_raw_lightcurve(lc: Any, tic_id: str = "", sectors_str: str = "", *, flat: Any = None,
                        sector_ranges: list | None = None, signals: list | None = None) -> plt.Figure:
    """PDCSAP flux per sector, with the detrending trend (from *flat*) and transit markers."""
    t = np.asarray(lc.time.value, dtype=float)
    f = np.asarray(lc.flux.value, dtype=float)
    good = np.isfinite(t) & np.isfinite(f)
    t, f = t[good], f[good]
    segs = _segments(t, sector_ranges)
    f_ppt = np.full(t.size, np.nan)
    norm = np.full(t.size, np.nan)
    for _, m in segs:
        med = np.nanmedian(f[m])
        norm[m] = f[m] / med
        f_ppt[m] = (norm[m] - 1.0) * 1e3
    trend_ppt = None
    if flat is not None:
        tf = np.asarray(flat.time.value, dtype=float)
        ff = np.asarray(flat.flux.value, dtype=float)
        ia, ib = _match(t, tf)
        trend_ppt = np.full(t.size, np.nan)
        with np.errstate(invalid="ignore", divide="ignore"):
            trend_ppt[ia] = (norm[ia] / ff[ib] - 1.0) * 1e3
    with mnras_context():
        return _lightcurve_grid(t, f_ppt, trend_ppt=trend_ppt, ranges=sector_ranges, signals=signals,
                                title=target_label(tic_id, sectors_str) + "  ·  SPOC PDCSAP flux",
                                ylabel="Relative flux [ppt]")


def plot_flattened_lightcurve(lc: Any, tic_id: str = "", sectors_str: str = "", *,
                              sector_ranges: list | None = None, signals: list | None = None) -> plt.Figure:
    """The detrended light curve searched by TLS, per sector, with transit markers."""
    t = np.asarray(lc.time.value, dtype=float)
    f = np.asarray(lc.flux.value, dtype=float)
    good = np.isfinite(t) & np.isfinite(f)
    t, f = t[good], (f[good] - 1.0) * 1e3
    with mnras_context():
        return _lightcurve_grid(t, f, trend_ppt=None, ranges=sector_ranges, signals=signals,
                                title=target_label(tic_id, sectors_str) + "  ·  detrended (searched by TLS)",
                                ylabel="Detrended flux [ppt]")


def plot_clean_lightcurve(lc: Any, tic_id: str = "", sectors_str: str = "", **kw: Any) -> plt.Figure:
    return plot_raw_lightcurve(lc, tic_id=tic_id, sectors_str=sectors_str, **kw)


def plot_sector_detrending(pre: Any, trend: Any, flat: Any, *, sector: Any = "",
                           protected: np.ndarray | None = None) -> plt.Figure:
    """One sector: normalised PDCSAP with the trend (protected in-transit cadences marked),
    and the detrended result below it, in ppt."""
    from matplotlib.lines import Line2D

    with mnras_context():
        fig, (a1, a2) = plt.subplots(2, 1, figsize=(PAGE_IN, 2.6), sharex=True,
                                     gridspec_kw={"hspace": 0.06})
        t = np.asarray(pre.time.value, float)
        f = np.asarray(pre.flux.value, float)
        med = np.nanmedian(f)
        y = (f / med - 1.0) * 1e3
        raw_points(a1, t, y, ms=0.8)
        if protected is not None and np.any(protected):
            a1.plot(t[protected], y[protected], ls="none", marker=".", ms=1.2,
                    color=PALETTE["red"], rasterized=True, zorder=3)
        tt = np.asarray(trend.time.value, float)
        _line_with_gaps(a1, tt, (np.asarray(trend.flux.value, float) / med - 1.0) * 1e3,
                        color=PALETTE["blue"], lw=0.9, zorder=5)
        a1.set_ylim(*_robust_limits([y]))
        a1.set_ylabel("PDCSAP [ppt]")
        t2 = np.asarray(flat.time.value, float)
        y2 = (np.asarray(flat.flux.value, float) - 1.0) * 1e3
        raw_points(a2, t2, y2, ms=0.8)
        tb, yb, _ = bin_series(t2, y2, BIN_MIN / 1440.0)
        a2.plot(tb, yb, ls="none", marker="o", ms=1.1, mew=0, color=PALETTE["ink"], rasterized=True)
        a2.axhline(0.0, color=PALETTE["neutral"], lw=0.5, zorder=0)
        a2.set_ylim(*_robust_limits([y2]))
        a2.set_ylabel("Detrended [ppt]")
        a2.set_xlabel(r"Time [BTJD]")
        handles = [Line2D([], [], ls="none", marker=".", ms=3, color=PALETTE["grey"], label="2-min cadence"),
                   Line2D([], [], color=PALETTE["blue"], lw=1.0, label="Savitzky–Golay trend"),
                   Line2D([], [], ls="none", marker=".", ms=3, color=PALETTE["red"],
                          label="In-transit (excluded from trend)"),
                   Line2D([], [], ls="none", marker="o", ms=2.5, color=PALETTE["ink"], label=f"{BIN_MIN:.0f}-min bins")]
        a1.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=4, borderaxespad=0.2)
        a1.text(0.01, 0.94, f"Sector {sector}", transform=a1.transAxes, ha="left", va="top", fontsize=7,
                bbox=dict(fc="white", ec="none", pad=0.6, alpha=0.8), zorder=7)
        return fig
