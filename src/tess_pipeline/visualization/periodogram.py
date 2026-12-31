"""
visualization/periodogram.py — TLS search figure (MNRAS style, printed size).

One figure per target, rows from top to bottom:

(a) Full-range TLS SDE spectrum of the detrended light curve (before any catalogue signal is
    masked): the detection periodogram. Its SDE is a genuine significance. The signal
    periods, their aliases (P/3, P/2, 2P, 3P) and the SDE threshold are marked.
(b) One row per signal:
    * catalogue signals: the TLS *refinement* window around the catalogue period, shown as
      signal residue SR against ΔP = P − P_cat (minutes), with the catalogue ±1σ range.
      A narrow-window SDE is not a significance and is not shown;
    * blind detections: the broad SDE spectrum zoomed on the detected peak;
    then the light curve folded at the TLS ephemeris with the TLS model, and the depth of
    each individual transit (odd and even transits separated).
(c) Residual search: the SDE spectrum after all accepted signals (and TFOPWG FP/FA
    signals) are masked, with the threshold for accepting a further signal.

BLS results fall back to a single spectrum panel (``plot_bls_periodogram``).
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
    panel_label,
    raw_points,
)

ALIASES = ((1 / 3, "P/3"), (0.5, "P/2"), (2.0, "2P"), (3.0, "3P"))


def _arr(x: Any) -> np.ndarray:
    return np.asarray(x if x is not None else [], dtype=float)


def _det_list(detections: Any) -> list[dict[str, Any]]:
    if isinstance(detections, dict) and "detections" in detections:
        return list(detections["detections"])
    if isinstance(detections, (list, tuple)):
        return list(detections)
    return [detections] if detections else []


def _label(det: dict[str, Any], i: int) -> str:
    toi = det.get("catalogue_toi")
    return f"TOI-{toi}" if toi else f"Signal {i + 1}"


def _envelope(periods: np.ndarray, power: np.ndarray, nbins: int = 2500) -> tuple[np.ndarray, np.ndarray]:
    """Maximum SDE in equal log-period bins: keeps every peak, avoids a solid band of
    250 000 overplotted noise samples. Spectra shorter than *nbins* are returned as is."""
    if periods.size <= 2 * nbins:
        return periods, power
    edges = np.geomspace(periods.min(), periods.max() * (1 + 1e-9), nbins + 1)
    idx = np.digitize(periods, edges) - 1
    out_p, out_s = [], []
    for k in np.unique(idx):
        m = idx == k
        j = np.argmax(power[m])
        out_p.append(periods[m][j])
        out_s.append(power[m][j])
    return np.asarray(out_p), np.asarray(out_s)


def _spectrum_panel(ax: Any, periods: np.ndarray, power: np.ndarray, *, threshold: float,
                    marks: list[tuple[float, str, str]], alias_of: float | None,
                    masked: list[float] | None = None) -> None:
    """SDE against log period, threshold line, marked periods and aliases."""
    import matplotlib.transforms as mtransforms

    o = np.argsort(periods)
    periods, power = _envelope(periods[o], power[o])
    ax.plot(periods, power, color=PALETTE["ink"], lw=0.5)
    ax.set_xscale("log")
    ax.set_xlim(periods.min(), periods.max())
    top = max(np.nanmax(power) * 1.18, threshold * 1.25)
    ax.set_ylim(min(0.0, np.nanmin(power)), top)
    ax.axhline(threshold, color=PALETTE["neutral"], lw=0.6, ls=(0, (4, 2)))
    ax.text(periods.min() * 1.03, threshold, f"SDE = {threshold:g}", va="bottom", ha="left",
            fontsize=6, color=PALETTE["neutral"])
    trans = mtransforms.blended_transform_factory(ax.transData, ax.transAxes)
    if alias_of:
        for f, name in ALIASES:
            pa = alias_of * f
            if periods.min() < pa < periods.max():
                ax.plot([pa], [0.985], marker="|", ms=4, mew=0.6, color=PALETTE["neutral"],
                        transform=trans, clip_on=False)
                ax.text(pa, 0.93, name, transform=trans, ha="center", va="top", fontsize=5.5,
                        color=PALETTE["neutral"])
    for p in masked or []:
        if periods.min() < p < periods.max():
            ax.axvline(p, color=PALETTE["lightgrey"], lw=2.5, zorder=0)
    for p, name, colour in marks:
        if p and periods.min() < p < periods.max():
            ax.plot([p], [0.985], marker="v", ms=4, mew=0, color=colour, transform=trans,
                    clip_on=False, zorder=6)
            ax.text(p * 1.02, 0.985, name, transform=trans, ha="left", va="top", fontsize=6,
                    color=colour)
    ax.set_ylabel("SDE")


def _peak_text(ax: Any, s: dict[str, Any], extra: str = "") -> None:
    sde, p = s.get("sde"), s.get("period")
    if sde is None or p is None:
        return
    txt = f"highest peak: $P$ = {p:.5f} d, SDE = {sde:.1f}"
    fap = s.get("fap")
    if fap is not None and np.isfinite(fap):
        # 8.0e-5 is the floor of TLS's FAP table (Hippke & Heller 2019), not a measurement
        txt += ", FAP < 8e-5" if fap <= 8.05e-5 else f", FAP = {fap:.1e}"
    ax.text(0.99, 0.80, txt + extra, transform=ax.transAxes, ha="right", va="top", fontsize=6.5,
            bbox=dict(fc="white", ec="none", pad=0.8, alpha=0.85))


def _refinement_panel(ax: Any, det: dict[str, Any], cat: dict[str, Any] | None, colour: str) -> None:
    raw = det.get("tls_result")
    if raw is None or isinstance(raw, str) or not hasattr(raw, "SR"):
        ax.text(0.5, 0.5, "no TLS refinement\n(catalogue ephemeris used)", transform=ax.transAxes,
                ha="center", va="center", fontsize=6.5, color=PALETTE["neutral"])
        ax.set_yticks([])
        return
    p = _arr(raw.periods)
    sr = _arr(raw.SR)
    p_cat = (cat or {}).get("period") or float(det.get("catalogue_period") or det["period"])
    dp = (p - p_cat) * 1440.0
    o = np.argsort(dp)
    ax.plot(dp[o], sr[o], color=PALETTE["ink"], lw=0.7)
    err = (cat or {}).get("period_err")
    if err:
        ax.axvspan(-err * 1440.0, err * 1440.0, color=PALETTE["lightgrey"], lw=0, zorder=0)
    ax.axvline(0.0, color=PALETTE["neutral"], lw=0.5, ls=(0, (3, 2)))
    ax.axvline((float(raw.period) - p_cat) * 1440.0, color=colour, lw=0.9)
    ax.set_xlim(dp.min(), dp.max())
    ax.set_ylim(min(sr.min(), 0.95 * sr.max()) - 0.02, 1.02)
    ax.set_xlabel(r"$P - P_\mathrm{TOI}$ [min]")
    ax.set_ylabel("Signal residue")
    unc = getattr(raw, "period_uncertainty", None)
    txt = f"$P$ = {float(raw.period):.6f}"
    if unc and np.isfinite(unc):
        txt += rf" $\pm$ {unc:.6f}"
    ax.text(0.03, 0.06, txt + " d", transform=ax.transAxes, fontsize=6, ha="left", va="bottom")


def _zoom_panel(ax: Any, det: dict[str, Any], colour: str, threshold: float) -> None:
    p = _arr(det.get("tls_periods_broad") or det.get("tls_periods"))
    s = _arr(det.get("tls_power_broad") or det.get("tls_power"))
    if not p.size:
        ax.text(0.5, 0.5, "spectrum not stored", transform=ax.transAxes, ha="center", fontsize=6.5)
        return
    p0 = det["period"]
    m = (p > 0.95 * p0) & (p < 1.05 * p0)
    if m.sum() < 5:
        m = np.ones(p.size, bool)
    o = np.argsort(p[m])
    ax.plot(p[m][o], s[m][o], color=PALETTE["ink"], lw=0.7)
    ax.axvline(p0, color=colour, lw=0.9)
    ax.axhline(threshold, color=PALETTE["neutral"], lw=0.6, ls=(0, (4, 2)))
    ax.set_xlabel(r"Period [d]")
    ax.set_ylabel("SDE")


def _fold_panel(ax: Any, det: dict[str, Any], colour: str) -> None:
    raw = det.get("tls_result")
    if raw is None or isinstance(raw, str) or not hasattr(raw, "folded_phase"):
        raw = det.get("tls_result_broad")
    if raw is None or isinstance(raw, str) or not hasattr(raw, "folded_phase"):
        ax.text(0.5, 0.5, "no TLS fold available", transform=ax.transAxes, ha="center",
                va="center", fontsize=6.5, color=PALETTE["neutral"])
        return
    P = float(raw.period)
    tls_h = float(raw.duration) * 24.0 if np.isfinite(raw.duration) else None
    dur_h = float(det.get("duration_hr") or tls_h or 2.0)     # adopted T14 (catalogue if TLS missed)
    half = max(3.0 * dur_h, 2.0)
    x = (_arr(raw.folded_phase) - 0.5) * P * 24.0
    y = (_arr(raw.folded_y) - 1.0) * 1e3
    m = np.abs(x) < half
    raw_points(ax, x[m], y[m], ms=0.8)
    bw = float(np.clip(dur_h / 8.0, 2.0 / 60.0, 1.0))
    xb, yb, eb = bin_series(x[m], y[m], bw)
    ax.errorbar(xb, yb, eb, fmt="o", ms=1.8, color=PALETTE["ink"], mew=0, elinewidth=0.5, zorder=4)
    xm = (_arr(raw.model_folded_phase) - 0.5) * P * 24.0
    ym = (_arr(raw.model_folded_model) - 1.0) * 1e3
    mm = np.abs(xm) < half
    o = np.argsort(xm[mm])
    ax.plot(xm[mm][o], ym[mm][o], color=colour, lw=1.0, zorder=5)
    lo = min(np.nanmin(ym[mm]) if mm.any() else 0.0, np.nanmin(yb) if yb.size else 0.0)
    spread = np.nanstd(yb[np.abs(xb) > 1.5 * dur_h / 2]) if yb.size > 5 else 0.0
    pad = max(0.25 * abs(lo), 4 * spread, 0.05)
    ax.set_ylim(lo - pad, max(np.nanmax(yb) if yb.size else 0.0, 0.0) + pad)
    ax.set_xlim(-half, half)
    ax.set_xlabel("Hours from mid-transit")
    ax.set_ylabel("Detrended flux [ppt]")
    depth_ppm = (1.0 - float(raw.depth)) * 1e6 if np.isfinite(raw.depth) else None
    txt = f"$T_{{14}}$ = {dur_h:.2f} h"
    if tls_h is not None and abs(tls_h / dur_h - 1.0) > 0.25:
        txt += f" (TLS grid: {tls_h:.2f} h)"
    if depth_ppm is not None:
        txt += f"\ndepth = {depth_ppm:.0f} ppm"
    if np.isfinite(getattr(raw, "snr", np.nan)):
        txt += f"\nS/N = {float(raw.snr):.1f}"
    ax.text(0.03, 0.06, txt, transform=ax.transAxes, fontsize=6, ha="left", va="bottom")


def _depths_panel(ax: Any, det: dict[str, Any]) -> None:
    raw = det.get("tls_result")
    if raw is None or isinstance(raw, str) or not hasattr(raw, "transit_depths"):
        raw = det.get("tls_result_broad")
    if raw is None or isinstance(raw, str) or not hasattr(raw, "transit_depths"):
        ax.set_visible(False)
        return
    d = (1.0 - _arr(raw.transit_depths)) * 1e3
    e = _arr(raw.transit_depths_uncertainties) * 1e3
    n = np.arange(d.size)                       # epoch number (parity = odd/even)
    ok = np.isfinite(d) & np.isfinite(e) & (e > 0)
    rank = np.cumsum(ok)                        # x: sequential index of transits with data
    for parity, colour, marker, name in ((1, CATEGORICAL[0], "o", "odd"), (0, CATEGORICAL[1], "s", "even")):
        sel = ok & ((n + 1) % 2 == parity)
        if sel.any():
            ax.errorbar(rank[sel], d[sel], e[sel], fmt=marker, ms=2.0, color=colour, mew=0,
                        elinewidth=0.5, label=name)
    for attr, colour in (("depth_mean_odd", CATEGORICAL[0]), ("depth_mean_even", CATEGORICAL[1])):
        val = getattr(raw, attr, None)
        if val is not None and np.isfinite(val[0]):
            mu, sd = (1.0 - val[0]) * 1e3, val[1] * 1e3
            ax.axhspan(mu - sd, mu + sd, color=colour, alpha=0.15, lw=0)
            ax.axhline(mu, color=colour, lw=0.7)
    ax.set_xlabel("Observed transit (sequence)")
    ax.set_ylabel("Depth [ppt]")
    if ok.any():
        lo, hi = np.percentile(d[ok] - e[ok], 1), np.percentile(d[ok] + e[ok], 99)
        ax.set_ylim(lo - 0.1 * (hi - lo), hi + 0.45 * (hi - lo))
    oe = getattr(raw, "odd_even_mismatch", None)
    txt = f"odd–even: {oe:.1f}$\\sigma$" if oe is not None and np.isfinite(oe) else ""
    ax.legend(loc="upper left", ncol=2, fontsize=6, handletextpad=0.2, columnspacing=0.8)
    if txt:
        ax.text(0.97, 0.94, txt, transform=ax.transAxes, ha="right", va="top", fontsize=6)
    ax.text(0.97, 0.06, f"{int(ok.sum())} transits with data", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=6, color=PALETTE["neutral"])


def plot_tls_periodogram(detections: Any, tic_id: str = "", sectors_str: str = "",
                         mode: str | None = None, *, full_search: dict[str, Any] | None = None,
                         residual_searches: list[dict[str, Any]] | None = None,
                         catalogue: list[dict[str, Any]] | None = None,
                         sde_threshold: float = 9.0) -> plt.Figure:
    """TLS search summary figure (see module docstring). *mode* is accepted for backward
    compatibility and ignored: the figure always shows full, refinement and residual searches."""
    dets = [d for d in _det_list(detections) if isinstance(d, dict)]
    cat_by_toi = {str(c.get("toi")): c for c in (catalogue or []) if c.get("toi") is not None}
    resid = [r for r in (residual_searches or []) if r.get("periods")]
    has_full = bool(full_search and full_search.get("periods"))
    rows = (["full"] if has_full else []) + [f"det{i}" for i in range(len(dets))] + (["resid"] if resid else [])
    heights = {"full": 1.25, "resid": 1.05}
    hr = [heights.get(r, 1.45) for r in rows]

    with mnras_context():
        fig = plt.figure(figsize=(PAGE_IN, sum(hr) + 0.25 * len(rows) + 0.2))
        gs = fig.add_gridspec(len(rows), 3, height_ratios=hr, hspace=0.75, wspace=0.38,
                              left=0.075, right=0.99, top=0.94, bottom=0.07)
        letter = iter("abcdefghijklmnop")
        colours = {i: CATEGORICAL[i % len(CATEGORICAL)] for i in range(len(dets))}
        marks = [(d.get("period"), _label(d, i), colours[i]) for i, d in enumerate(dets)]

        for r, row in enumerate(rows):
            if row == "full":
                ax = fig.add_subplot(gs[r, :])
                _spectrum_panel(ax, _arr(full_search["periods"]), _arr(full_search["power"]),
                                threshold=sde_threshold, marks=marks,
                                alias_of=dets[0]["period"] if dets else full_search.get("period"))
                _peak_text(ax, full_search)
                ax.set_xlabel("Period [d]")
                ax.text(0.0, 1.10, f"({next(letter)}) full-range search of the detrended light curve",
                        transform=ax.transAxes, ha="left", va="bottom", fontsize=7.5)
            elif row == "resid":
                ax = fig.add_subplot(gs[r, :])
                last = resid[-1]
                _spectrum_panel(ax, _arr(last["periods"]), _arr(last["power"]), threshold=sde_threshold,
                                marks=[], alias_of=None, masked=[d.get("period") for d in dets])
                verdict = ("" if last.get("accepted") else
                           f"  ·  below threshold: no further signal")
                _peak_text(ax, last, verdict)
                ax.set_xlabel("Period [d]")
                ax.text(0.0, 1.10, f"({next(letter)}) residual search, accepted signals masked",
                        transform=ax.transAxes, ha="left", va="bottom", fontsize=7.5)
            else:
                i = int(row[3:])
                det, colour = dets[i], colours[i]
                axes = [fig.add_subplot(gs[r, c]) for c in range(3)]
                if det.get("search_window") == "broad" or det.get("source") == "search":
                    _zoom_panel(axes[0], det, colour, sde_threshold)
                    head = f"{_label(det, i)}: blind detection"
                else:
                    _refinement_panel(axes[0], det, cat_by_toi.get(str(det.get("catalogue_toi"))), colour)
                    head = f"{_label(det, i)}: catalogue period refined"
                    disp = det.get("catalogue_tfopwg_disp")
                    if disp:
                        head += f" (TFOPWG {disp})"
                _fold_panel(axes[1], det, colour)
                _depths_panel(axes[2], det)
                axes[0].text(0.0, 1.06, f"({next(letter)}) {head}", transform=axes[0].transAxes,
                             ha="left", va="bottom", fontsize=7.5, color=colour)

        fig.text(0.075, 1.0, f"TIC {tic_id}  ·  sectors {sectors_str}  ·  Transit Least Squares",
                 fontsize=7, ha="left", va="top", color=PALETTE["neutral"])
        return fig


def plot_bls_periodogram(detections: Any, tic_id: str = "", sectors_str: str = "",
                         mode: str | None = None, sde_threshold: float = 9.0) -> plt.Figure:
    """BLS power spectrum, one panel per detection."""
    dets = [d for d in _det_list(detections) if isinstance(d, dict)]
    with mnras_context():
        fig, axes = plt.subplots(len(dets) or 1, 1, figsize=(PAGE_IN, 1.5 * max(len(dets), 1) + 0.3),
                                 squeeze=False)
        for i, (ax, det) in enumerate(zip(axes[:, 0], dets)):
            p = _arr(det.get("bls_periods_broad") or det.get("bls_periods"))
            s = _arr(det.get("bls_power_broad") or det.get("bls_power"))
            if p.size:
                o = np.argsort(p)
                ax.plot(p[o], s[o], color=PALETTE["ink"], lw=0.5)
                ax.set_xscale("log")
                ax.set_xlim(p.min(), p.max())
            ax.axvline(det["period"], color=CATEGORICAL[i % 6], lw=0.8)
            ax.set_ylabel("BLS power")
            panel_label(ax, f"({'abcdef'[i]}) {_label(det, i)}: $P$ = {det['period']:.5f} d")
        axes[-1, 0].set_xlabel("Period [d]")
        fig.text(0.0, 1.0, f"TIC {tic_id}  ·  sectors {sectors_str}  ·  BLS", fontsize=7,
                 ha="left", va="bottom", color=PALETTE["neutral"])
        return fig
