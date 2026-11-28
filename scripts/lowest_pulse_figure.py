"""The lowest pulse SOC of each LUT: below it, only the smoothing sets the LUT.

Usage: python scripts/lowest_pulse_figure.py

Writes reports/figures/lowest_pulse_soc.png: one grid per granularity, rows by
C-rate, columns by temperature.  Each cell is the lowest SOC of the pulses
that the fit of that C-rate and granularity uses at that temperature.  The fit
uses only the step-downs that end at or above that SOC, so it is the lowest
SOC with any data in the LUT.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from ecm_hppc_granularity.hppc_study import C_RATES, GRANULARITIES, lowest_pulse
from ecm_hppc_granularity.plots import MUTED, TEMP_ORDER, color_bar, draw_grid

ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    fig, axes = plt.subplots(1, len(GRANULARITIES), figsize=(12, 3.8), sharey=True)
    for ax, granularity in zip(axes, GRANULARITIES, strict=True):
        lowest = lowest_pulse(granularity)
        grid = np.array(
            [[lowest.get((t, c), np.nan) for t in TEMP_ORDER] for c in C_RATES]
        )
        image = draw_grid(
            ax, grid, [f"{c:g} C" for c in C_RATES], f"{granularity} % granularity"
        )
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
