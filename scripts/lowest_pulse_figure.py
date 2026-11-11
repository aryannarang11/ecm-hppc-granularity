"""The lowest pulse SOC of each LUT: below it, only the smoothing sets the LUT.

Usage: python scripts/lowest_pulse_figure.py

Writes reports/figures/lowest_pulse_soc.png: one grid per test step, rows by
C-rate, columns by temperature.  Each cell is the lowest SOC of the pulses
that the fit of that C-rate and test step uses at that temperature.  The fit
uses only the step-downs that end at or above that SOC, so it is the lowest
SOC with any data in the LUT.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from drive_cycle_figure import INK, MUTED, TEMPS, TEST_STEPS, lowest_pulse
from matplotlib.colors import LinearSegmentedColormap
from param_vs_current import C_RATES

ROOT = Path(__file__).resolve().parents[1]
#: Steps 100 to 700 of the dataviz blue ramp: a higher limit is darker.
BLUE = LinearSegmentedColormap.from_list(
    "blue", ["#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"]
)
TEMP_ORDER = sorted(TEMPS)


#: The top of the color scale, shared with test_coverage_figure.py.
SOC_MAX = 1.0


def draw_grid(ax, grid: np.ndarray, rows: list[str], title: str):
    """One heatmap grid: rows by ``rows``, columns by temperature."""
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
    bar = fig.colorbar(image, ax=axes, fraction=0.025, pad=0.02)
    bar.set_label(label, color=INK)
    bar.ax.tick_params(colors=MUTED, labelsize=8)
    bar.outline.set_visible(False)


def main() -> None:
    fig, axes = plt.subplots(1, len(TEST_STEPS), figsize=(12, 3.8), sharey=True)
    for ax, step in zip(axes, TEST_STEPS, strict=True):
        lowest = lowest_pulse(step)
        grid = np.array(
            [[lowest.get((t, c), np.nan) for t in TEMP_ORDER] for c in C_RATES]
        )
        image = draw_grid(ax, grid, [f"{c:g} C" for c in C_RATES], f"{step} % step")
    color_bar(fig, image, axes, "lowest pulse SOC")
    fig.suptitle(
        "Lowest SOC with data in each LUT (pulses; the step-downs stop at the "
        "same SOC).  Below it, the LUT only continues the trend (smoothing).",
        x=0.01,
        ha="left",
        color=MUTED,
        fontsize=10,
    )
    out = ROOT / "reports" / "figures" / "lowest_pulse_soc.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
