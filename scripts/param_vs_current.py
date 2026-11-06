"""The LUT parameters against the pulse current, to choose the current axis.

Usage: python scripts/param_vs_current.py

Reads the all-levels LUTs (data/luts/{C_RATE}C.pkl) and writes
reports/figures/param_vs_current.png: R0, R1, R2, tau1, tau2 against the
measured pulse current, at three SOC nodes, one line per temperature node.

Also prints a check of three current axes for the interpolation (the log
parameter is linear in I, in log I or in 1/I): each inner current is removed
and interpolated from its two neighbours, at all SOC and temperature nodes.
"""

import pickle
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import polars as pl

from battery_sandbox import data, fit_ecm

ROOT = Path(__file__).resolve().parents[1]
C_RATES = (0.5, 1.0, 1.9, 3.9)
SOC_SHOWN = (0.2, 0.5, 0.9)
PARAMS = ("R0", "R1", "R2", "tau1", "tau2")
UNITS = {"R": ("mΩ", 1000), "t": ("s", 1)}
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
#: Categorical slots 1 to 5 of the dataviz default palette, with a marker each.
TEMP_STYLE = {
    -20: ("#2a78d6", "o"),
    -10: ("#eb6834", "s"),
    0: ("#1baf7a", "^"),
    10: ("#eda100", "D"),
    25: ("#e87ba4", "v"),
}
AXES = {"I": lambda i: i, "log I": np.log, "1/I": lambda i: 1 / i}


def pulse_currents() -> dict[float, float]:
    """Median |current| of the qualified pulse rows, by C-rate, in A."""
    labeled = fit_ecm.label_pulses(
        data.load_fit(), capacity_ah=data.load_manifest()["capacity_ah"][0]
    )
    rows = (
        labeled.filter(pl.col("on") & pl.col("qualified"))
        .group_by("c_rate")
        .agg(pl.col("Current").abs().median())
    )
    return dict(rows.iter_rows())


def stacked() -> np.ndarray:
    """All parameters of all C-rates: shape (C-rate, parameter, temperature, SOC).

    3.9 C has no -20 degC pulses, so its -20 degC nodes are NaN.
    """
    grids = []
    for c_rate in C_RATES:
        with open(ROOT / "data" / "luts" / f"{c_rate:g}C.pkl", "rb") as f:
            lut = pickle.load(f)["lut"]
        grid = np.concatenate([lut.r0[None], lut.r, lut.tau])
        if c_rate == 3.9:
            grid[:, lut.temp_degc == -20] = np.nan
        grids.append(grid)
    return np.stack(grids), lut.temp_degc, lut.soc


def check_axes(params: np.ndarray, current: np.ndarray) -> pl.DataFrame:
    """Error of each current axis when an inner current is interpolated from its neighbours."""
    log_p = np.log(params)
    rows = []
    for k in range(1, len(current) - 1):
        for name, axis in AXES.items():
            x0, x, x1 = axis(current[k - 1 : k + 2])
            frac = (x - x0) / (x1 - x0)
            guess = log_p[k - 1] + frac * (log_p[k + 1] - log_p[k - 1])
            err = 100 * np.abs(np.expm1(guess - log_p[k]))  # in %
            for p, param in enumerate(PARAMS):
                rows.append(
                    {
                        "removed_a": round(float(current[k]), 2),
                        "axis": name,
                        "param": param,
                        "median_pct": float(np.nanmedian(err[p])),
                        "p90_pct": float(np.nanpercentile(err[p], 90)),
                    }
                )
    return pl.DataFrame(rows)


def plot(params, temps, socs, current, out: Path) -> None:
    fig, axes = plt.subplots(
        len(SOC_SHOWN), len(PARAMS), figsize=(16, 9), sharex=True, squeeze=False
    )
    for row, soc in enumerate(SOC_SHOWN):
        s = int(np.argmin(np.abs(socs - soc)))
        for col, param in enumerate(PARAMS):
            ax = axes[row, col]
            unit, scale = UNITS[param[0]]
            for t, temp in enumerate(temps):
                color, marker = TEMP_STYLE[int(temp)]
                ax.plot(
                    current,
                    scale * params[:, col, t, s],
                    color=color,
                    lw=2,
                    marker=marker,
                    ms=7,
                    mec="white",
                    mew=1.2,
                    label=f"{temp:g} °C",
                )
            ax.set_yscale("log")
            ax.set_xscale("log")
            ax.set_xticks(current, [f"{i:.1f}" for i in current])
            ax.minorticks_off()
            ax.grid(True, color=GRID, lw=0.8)
            ax.set_axisbelow(True)
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
            for side in ("left", "bottom"):
                ax.spines[side].set_color(MUTED)
            ax.tick_params(colors=MUTED, labelsize=8)
            if row == 0:
                name = param.replace("tau", "τ")
                ax.set_title(f"{name} ({unit}, log)", color=INK, fontsize=11)
            if col == 0:
                ax.set_ylabel(f"SOC {socs[s]:g}", color=INK)
            if row == len(SOC_SHOWN) - 1:
                ax.set_xlabel("pulse current (A, log)", color=INK)
    axes[0, -1].legend(frameon=False, labelcolor=INK, fontsize=9, loc="best")
    fig.suptitle(
        "All-levels LUTs: node values against the pulse current (no -20 °C at 3.9 C)",
        x=0.01,
        ha="left",
        color=MUTED,
        fontsize=10,
    )
    fig.tight_layout()
    fig.savefig(out, dpi=150)


def main() -> None:
    by_rate = pulse_currents()
    current = np.array([by_rate[c] for c in C_RATES])
    print("pulse current (A):", dict(zip(C_RATES, current.round(3), strict=True)))
    params, temps, socs = stacked()
    pl.Config.set_tbl_rows(50)
    print(
        "interpolation error at the removed current, over all nodes (%):",
        check_axes(params, current)
        .pivot(on="axis", index=["removed_a", "param"], values="median_pct")
        .with_columns(pl.selectors.numeric().exclude("removed_a").round(1)),
    )
    plot(
        params,
        temps,
        socs,
        current,
        ROOT / "reports" / "figures" / "param_vs_current.png",
    )


if __name__ == "__main__":
    main()
