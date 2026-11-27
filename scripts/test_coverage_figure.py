"""The lowest SOC that each HPPC test measured, from the raw test logs.

Usage: python scripts/test_coverage_figure.py

Writes reports/figures/test_coverage.png, a grid in the style of
lowest_pulse_soc.png: rows by C-rate, columns by temperature.  Each cell is
the lowest SOC of any pulse that the test tried at that C-rate, also the
pulses that hit the 2.5 V limit and that the fit cannot use.  The last row is
the lowest SOC that the test reached at any current (HPPC and step-down
logs).  No granularity and no fit.

SOC = 1 + Ah / capacity (C/20), with Ah from the shared counter, which is 0
at the start of each test.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import polars as pl

from ecm_hppc_granularity import data, fit_ecm
from ecm_hppc_granularity.hppc_study import C_RATES
from ecm_hppc_granularity.plots import MUTED, TEMP_ORDER, color_bar, draw_grid

ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    capacity_ah = data.load_manifest()["capacity_ah"][0]
    labeled = fit_ecm.label_pulses(data.load_fit(), capacity_ah=capacity_ah)
    rows = (
        labeled.filter(pl.col("pulse_id").is_not_null())
        .group_by("temp_degc", "c_rate")
        .agg(pl.col("soc").min())
        .iter_rows()
    )
    tried = {(t, c): s for t, c, s in rows}
    reached = {}
    for temp, log in data.step_down_logs().items():
        valid = log.filter(pl.col("Voltage") > 2.0)  # one logger row reads 0 V
        reached[temp] = min(
            1 + valid["Ah"].min() / capacity_ah,
            labeled.filter(pl.col("temp_degc") == temp)["soc"].min(),
        )
    grid = np.array(
        [[tried.get((t, c), np.nan) for t in TEMP_ORDER] for c in C_RATES]
        + [[reached[t] for t in TEMP_ORDER]]
    )
    fig, ax = plt.subplots(figsize=(5.2, 4.2))
    image = draw_grid(
        ax,
        grid,
        [f"{c:g} C pulse" for c in C_RATES] + ["test"],
        "Lowest measured SOC during a pulse / test",
    )
    ax.axhline(len(C_RATES) - 0.5, color="white", lw=6)
    color_bar(fig, image, ax, "SOC")
    fig.text(
        0.01,
        -0.04,
        "Pulse cells: the lowest SOC of all pulses that the test ran at that "
        "C-rate, including pulses that\n"
        "the fit does not use (cut short at 2.5 V, without the full 20 min rest).\n"
        "Test cells: the SOC at the end of the test (2.5 V).",
        ha="left",
        va="top",
        color=MUTED,
        fontsize=8,
    )
    out = ROOT / "reports" / "figures" / "test_coverage.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
