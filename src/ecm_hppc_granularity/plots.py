"""Shared style and parts of the study figures."""

from __future__ import annotations

import numpy as np
from matplotlib.colors import LinearSegmentedColormap

#: Text and axis colors of the dataviz default palette.
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
#: Steps 100 to 700 of the dataviz blue ramp: a higher value is darker.
BLUE = LinearSegmentedColormap.from_list(
    "blue", ["#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"]
)
#: The temperature columns of the heatmaps, cold to warm.
TEMP_ORDER = (-20, -10, 0, 10, 25)
#: The color scale of the SOC heatmaps.
SOC_MAX = 1.0


def draw_grid(ax, grid: np.ndarray, rows: list[str], title: str):
    """One SOC heatmap: rows by ``rows``, columns by TEMP_ORDER."""
    image = ax.imshow(grid, cmap=BLUE, vmin=0, vmax=SOC_MAX, aspect="auto")
    for r in range(grid.shape[0]):
        for col in range(grid.shape[1]):
            value = grid[r, col]
            missing = np.isnan(value)
            ax.text(
                col,
                r,
                "no pulses" if missing else f"{value:.2f}",
                ha="center",
                va="center",
                color=MUTED if missing else "white" if value > 0.45 * SOC_MAX else INK,
                fontsize=8 if missing else 10,
            )
    ax.set_xticks(range(len(TEMP_ORDER)), [f"{t} °C" for t in TEMP_ORDER])
    ax.set_yticks(range(len(rows)), rows)
    ax.set_title(title, color=INK, fontsize=11)
    ax.tick_params(colors=MUTED, labelsize=9, length=0)
    # A thin surface gap between the cells.
    ax.set_xticks(np.arange(-0.5, len(TEMP_ORDER)), minor=True)
    ax.set_yticks(np.arange(-0.5, len(rows)), minor=True)
    ax.grid(which="minor", color="white", lw=2)
    ax.tick_params(which="minor", length=0)
    for side in ax.spines.values():
        side.set_visible(False)
    return image


def color_bar(fig, image, axes, label: str) -> None:
    """A color bar beside ``axes``, in the figure style."""
    bar = fig.colorbar(image, ax=axes, fraction=0.025, pad=0.02)
    bar.set_label(label, color=INK)
    bar.ax.tick_params(colors=MUTED, labelsize=8)
    bar.outline.set_visible(False)
