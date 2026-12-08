"""
visualization/style.py — One plotting style for pipeline products and the paper.

Conventions (MNRAS):

* Widths: one column 3.32 in (84 mm), full page 6.97 in (177 mm). Figures are
  made at their printed size so fonts are never rescaled.
* Type: 8 pt STIX serif (matches the Times text of MNRAS), maths in STIX;
  7 pt tick labels and legends. Fonts embedded as TrueType (pdf.fonttype 42).
* Axes: ticks inwards on all four sides with minor ticks; thin (0.6 pt) frames.
* Colour: six validated categorical hues in fixed order (blue, brick red,
  teal, gold, violet, green), light grey for raw data and reference regions.
  Classes are also separated by marker shape (greyscale/CVD safe).
* Raw cadences are drawn as small grey rasterised points beneath binned black
  points with error bars, so vector PDFs stay small.

These conventions follow common astronomy practice and were informed by the
regmachado/templots (MNRAS templates) and ChenLiu-1996/figures4papers
(palette and minimalism) repositories; no code is copied from either.
"""

from __future__ import annotations

import contextlib
from pathlib import Path
from typing import Any, Iterator

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

COLUMN_IN = 3.32
PAGE_IN = 6.97

# Categorical order (fixed, never cycled). Validated with the dataviz
# palette checker (light surface): lightness band, chroma floor, adjacent-pair
# CVD separation ΔE ≥ 13 (deutan), normal-vision ΔE ≥ 23, contrast ≥ 3:1.
CATEGORICAL = ["#2A62B0", "#B64342", "#008B9E", "#C08A1E", "#8A4A8F", "#3C8D5A"]
PALETTE = {
    "blue": CATEGORICAL[0],
    "red": CATEGORICAL[1],
    "teal": CATEGORICAL[2],
    "gold": CATEGORICAL[3],
    "violet": CATEGORICAL[4],
    "green": CATEGORICAL[5],
    "ink": "#1B1B1B",          # text, binned data
    "grey": "#B9B8B8",         # raw cadences
    "lightgrey": "#E3E2E2",    # reference regions
    "neutral": "#7A7A7A",      # 'undetermined' class, reference lines
}

# Provisional dispositions take the categorical slots in fixed order; marker
# shape is a second encoding so classes survive greyscale and CVD.
DISPOSITION_STYLE = {
    "PLANET-LIKE": {"color": PALETTE["blue"], "marker": "o", "label": "Planet-like"},
    "V-SHAPED": {"color": PALETTE["red"], "marker": "s", "label": "V-shaped / grazing"},
    "BLEND-POSSIBLE": {"color": PALETTE["teal"], "marker": "^", "label": "Blend possible"},
    "EB-LIKE": {"color": PALETTE["gold"], "marker": "D", "label": "EB-like"},
    "UNDETERMINED": {"color": PALETTE["neutral"], "marker": "x", "label": "Undetermined"},
}

RC = {
    "font.family": "serif",
    "font.serif": ["STIXGeneral", "STIX Two Text", "TeX Gyre Termes", "Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 8,
    "axes.labelsize": 8,
    "axes.titlesize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 7,
    "legend.frameon": False,
    "legend.handlelength": 1.4,
    "legend.handletextpad": 0.4,
    "legend.borderaxespad": 0.3,
    "legend.labelspacing": 0.3,
    "axes.linewidth": 0.6,
    "axes.labelpad": 2.5,
    "axes.prop_cycle": mpl.cycler(color=CATEGORICAL),
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.minor.visible": True,
    "ytick.minor.visible": True,
    "xtick.major.size": 3.0,
    "ytick.major.size": 3.0,
    "xtick.minor.size": 1.6,
    "ytick.minor.size": 1.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.minor.width": 0.4,
    "ytick.minor.width": 0.4,
    "xtick.major.pad": 2.5,
    "ytick.major.pad": 2.5,
    "lines.linewidth": 1.0,
    "lines.markersize": 2.5,
    "errorbar.capsize": 0,
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.02,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.unicode_minus": True,
}


def mnras_style() -> None:
    """Apply the style globally."""
    mpl.rcParams.update(RC)


@contextlib.contextmanager
def mnras_context() -> Iterator[None]:
    """Apply the style only inside a ``with`` block."""
    with mpl.rc_context(RC):
        yield


# Backwards-compatible name used by v1 plotting modules
set_publication_style = mnras_style


def figsize(width: str | float = "column", aspect: float = 0.72) -> tuple[float, float]:
    """(width, height) in inches; *width* is 'column', 'page' or inches."""
    w = {"column": COLUMN_IN, "page": PAGE_IN}.get(width, width) if isinstance(width, str) else float(width)
    return (w, w * aspect)


def panel_label(ax: Any, text: str, *, loc: str = "upper left", **kw: Any) -> None:
    """Place '(a)'-style panel labels inside the axes corner."""
    x, ha = (0.035, "left") if "left" in loc else (0.965, "right")
    y, va = (0.94, "top") if "upper" in loc else (0.06, "bottom")
    ax.text(x, y, text, transform=ax.transAxes, ha=ha, va=va, fontsize=8, **kw)


def coloured_legend(ax: Any, **kw: Any) -> Any:
    """Legend without handles whose text takes the colour of each artist."""
    leg = ax.legend(handlelength=0, handletextpad=0, markerscale=0, **kw)
    for handle, text in zip(leg.legend_handles, leg.get_texts()):
        c = None
        for getter in ("get_color", "get_facecolor", "get_edgecolor"):
            if hasattr(handle, getter):
                c = getattr(handle, getter)()
                break
        if c is not None:
            c = np.atleast_2d(c)[0] if not isinstance(c, str) else c
            text.set_color(c)
        handle.set_visible(False)
    return leg


def bin_series(x: np.ndarray, y: np.ndarray, width: float, *, err: np.ndarray | None = None,
               min_count: int = 3) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Mean of *y* in bins of *width* in *x*; error = std/√n (or propagated *err*)."""
    x, y = np.asarray(x), np.asarray(y)
    if len(x) == 0:
        return np.array([]), np.array([]), np.array([])
    edges = np.arange(np.nanmin(x), np.nanmax(x) + width, width)
    idx = np.digitize(x, edges)
    xb, yb, eb = [], [], []
    for i in np.unique(idx):
        m = idx == i
        n = int(m.sum())
        if n < min_count:
            continue
        xb.append(np.mean(x[m]))
        yb.append(np.mean(y[m]))
        if err is not None:
            eb.append(np.sqrt(np.sum(np.asarray(err)[m] ** 2)) / n)
        else:
            eb.append(np.std(y[m], ddof=1) / np.sqrt(n))
    return np.array(xb), np.array(yb), np.array(eb)


def raw_points(ax: Any, x: np.ndarray, y: np.ndarray, **kw: Any) -> Any:
    """Unbinned cadences: small, light, rasterised (keeps PDFs small)."""
    opts = dict(ls="none", marker=".", ms=1.0, color=PALETTE["grey"], alpha=0.6, rasterized=True, zorder=1)
    opts.update(kw)
    return ax.plot(x, y, **opts)


def binned_points(ax: Any, x: np.ndarray, y: np.ndarray, e: np.ndarray, **kw: Any) -> Any:
    opts = dict(fmt="o", ms=2.2, color=PALETTE["ink"], mfc=PALETTE["ink"], mew=0, elinewidth=0.6, zorder=4)
    opts.update(kw)
    return ax.errorbar(x, y, e, **opts)


def save(fig: Any, path: str | Path, formats: tuple[str, ...] = ("pdf", "png")) -> list[Path]:
    """Save *fig* in each format (PDF for papers, PNG for reports) and close it."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    out = []
    for ext in formats:
        p = path.with_suffix(f".{ext}")
        fig.savefig(p)
        out.append(p)
    plt.close(fig)
    return out
