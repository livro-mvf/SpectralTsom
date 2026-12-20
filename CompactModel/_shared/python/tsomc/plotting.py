"""Shared figure style for CompactModel (vector PDF + PNG for inspection).

Colour use follows the validated palettes (dataviz validator, light mode):
* ordinal sweeps (5 ordered parameter values): one-hue blue ramp, light -> dark
  #86b6ef #5598e7 #2a78d6 #1c5cab #104281 (monotone L, light end 2.06:1);
* two categories (revised vs legacy): #2a78d6 (blue), #eb6834 (orange).
Identity is never colour-only: every multi-series panel has a legend, and
sweeps also vary line style where curves overlap.
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ORDINAL = ["#86b6ef", "#5598e7", "#2a78d6", "#1c5cab", "#104281"]
CATEGORICAL = ["#2a78d6", "#eb6834"]
INK = "#0b0b0b"
INK2 = "#52514e"
GRID = "#e4e3df"
STYLES = ["-", "--", "-.", ":", (0, (5, 1, 1, 1))]


def setup():
    plt.rcParams.update({
        "font.family": "serif", "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
        "legend.fontsize": 7.5, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False,
        "axes.spines.right": False, "lines.linewidth": 1.4, "legend.frameon": False,
        "savefig.bbox": "tight", "pdf.fonttype": 42,
    })


def ordinal(n):
    if n <= len(ORDINAL):
        idx = [round(i * (len(ORDINAL) - 1) / max(1, n - 1)) for i in range(n)]
        return [ORDINAL[i] for i in idx]
    raise ValueError("more than 5 ordered series: facet instead")


def save(fig, folder, stem):
    folder.mkdir(parents=True, exist_ok=True)
    fig.savefig(folder / f"{stem}.pdf")
    fig.savefig(folder / f"{stem}.png", dpi=160)
    plt.close(fig)


def panel_label(ax, text):
    ax.set_title(text, loc="left", color=INK, fontweight="bold")
