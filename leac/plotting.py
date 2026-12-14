"""Tufte-style plotting helpers: one panel per PDF, range frames, direct labels."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

STYLE = Path(__file__).with_name("style") / "tufte.mplstyle"
INK = "#1f1f1f"
MUTED = "#8c8c8c"
LIGHT = "#d9d9d9"
ACCENT = "#c44e52"      # FCC-ee
SECOND = "#4c72b0"      # EIC


def use_style():
    plt.style.use(str(STYLE))


def figure(w=4.2, h=3.2):
    use_style()
    fig, ax = plt.subplots(figsize=(w, h))
    return fig, ax


def range_frame(ax, x=None, y=None):
    """Range frame: spines span only the data range (given explicitly for log axes)."""
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if x is not None:
        ax.spines["bottom"].set_bounds(*x)
    if y is not None:
        ax.spines["left"].set_bounds(*y)
    ax.spines["bottom"].set_position(("outward", 4))
    ax.spines["left"].set_position(("outward", 4))


def label_end(ax, x, y, text, color=INK, dx=4, dy=0, ha="left", va="center", size=8, **kw):
    """Directly label a curve at (x, y) with a small offset in points."""
    ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points",
                ha=ha, va=va, color=color, fontsize=size, **kw)


def save(fig, path):
    path = Path(path).with_suffix(".pdf")
    if len(fig.axes) > 1:
        raise ValueError("Tufte rule: one panel per file")
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, format="pdf", bbox_inches="tight")
    plt.close(fig)
    return path


def log_ticks(ax, axis, values, labels=None):
    labels = labels or [_fmt(v) for v in values]
    if axis == "x":
        ax.set_xticks(values)
        ax.set_xticklabels(labels)
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    else:
        ax.set_yticks(values)
        ax.set_yticklabels(labels)
        ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())


def _fmt(v):
    e = np.log10(v)
    if abs(e - round(e)) < 1e-9:
        e = int(round(e))
        if -2 <= e <= 3:
            return f"{v:g}"
        return rf"$10^{{{e}}}$"
    return f"{v:g}"
