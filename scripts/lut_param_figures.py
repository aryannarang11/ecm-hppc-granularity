"""Fitted LUT values against SOC and temperature, 5 % granularity LUTs.

Usage: python scripts/lut_param_figures.py

Writes reports/figures/lut_params_{C_RATE}C.png: one figure per C-rate, one
heatmap per parameter (R0, R1, R2, tau1, tau2).  Columns are the SOC nodes,
rows the test temperatures.  The color scale is logarithmic, because the LUT
is interpolated (and smoothed) in ln(p), and it covers all nodes.  A black
line in each row marks the lowest pulse of that C-rate and temperature, at the
nearest cell edge: to its left, only the smoothing sets the LUT.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm
from matplotlib.ticker import LogLocator, NullFormatter

from ecm_hppc_granularity.hppc_study import C_RATES, load_luts, lowest_pulse
from ecm_hppc_granularity.plots import INK, MUTED

ROOT = Path(__file__).resolve().parents[1]
#: (title, unit, scale to the unit, value of a LUT)
PARAMS = (
    ("$R_0$", "mΩ", 1e3, lambda lut: lut.r0),
    ("$R_1$", "mΩ", 1e3, lambda lut: lut.r[0]),
    ("$R_2$", "mΩ", 1e3, lambda lut: lut.r[1]),
    (r"$\tau_1$", "s", 1.0, lambda lut: lut.tau[0]),
    (r"$\tau_2$", "s", 1.0, lambda lut: lut.tau[1]),
)


def _decades(low: float, high: float) -> list[float]:
    """The powers of 10 between low and high: the labeled color-bar ticks."""
    first, last = int(np.ceil(np.log10(low))), int(np.floor(np.log10(high)))
    return [10.0**k for k in range(first, last + 1)]


def main() -> None:
    lowest = lowest_pulse(5)
    out_dir = ROOT / "reports" / "figures"
    for c_rate, lut in zip(C_RATES, load_luts(5), strict=True):
        soc, temps = np.asarray(lut.soc), np.asarray(lut.temp_degc)
        half = (soc[1] - soc[0]) / 2
        x_edges = np.append(soc - half, soc[-1] + half)
        y_edges = np.arange(len(temps) + 1) - 0.5
        fig, axes = plt.subplots(len(PARAMS), 1, figsize=(10, 11), sharex=True)
        for ax, (name, unit, scale, value) in zip(axes, PARAMS, strict=True):
            grid = np.asarray(value(lut)) * scale
            image = ax.pcolormesh(
                x_edges,
                y_edges,
                grid,
                cmap="viridis",
                norm=LogNorm(grid.min(), grid.max()),
                edgecolors="white",
                lw=0.5,
            )
            ax.set_xlim(x_edges[0], x_edges[-1])
            for row, temp in enumerate(temps):
                low = lowest.get((int(temp), c_rate))
                if low is not None:
                    edge = x_edges[np.argmin(np.abs(x_edges - low))]
                    ax.plot([edge, edge], [row - 0.5, row + 0.5], color="black", lw=2)
            ax.set_yticks(range(len(temps)), [f"{t:g} °C" for t in temps])
            ax.set_ylabel(name, color=INK, fontsize=12, rotation=0, labelpad=22)
            ax.tick_params(colors=MUTED, labelsize=9, length=0)
            for side in ax.spines.values():
                side.set_visible(False)
            bar = fig.colorbar(image, ax=ax, fraction=0.03, pad=0.01)
            bar.set_label(unit, color=INK)
            bar.ax.tick_params(colors=MUTED, labelsize=8, which="both")
            bar.outline.set_visible(False)
            ticks = _decades(grid.min(), grid.max())
            bar.set_ticks(ticks, labels=[f"$10^{{{np.log10(v):.0f}}}$" for v in ticks])
            bar.ax.yaxis.set_minor_locator(
                LogLocator(subs=np.arange(2, 10), numticks=100)
            )
            bar.ax.yaxis.set_minor_formatter(NullFormatter())
        axes[-1].set_xlabel("SOC", color=INK)
        axes[-1].set_xticks(np.linspace(0, 1, 11))
        fig.suptitle(
            f"Fitted {c_rate:g} C LUT (5 % granularity, log color scale)\n"
            "Left of the black line (lowest pulse), only the smoothing sets the values.",
            x=0.01,
            ha="left",
            color=INK,
            fontsize=12,
        )
        fig.tight_layout()
        out = out_dir / f"lut_params_{c_rate:g}C.png"
        fig.savefig(out, dpi=100)
        plt.close(fig)
        print(f"wrote {out}")


if __name__ == "__main__":
    main()
