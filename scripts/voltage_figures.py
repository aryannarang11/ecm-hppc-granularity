"""Measured and modeled voltage of every scored drive cycle, 5 % granularity LUTs.

Usage: python scripts/voltage_figures.py

Reads data/drive/sim_s5.parquet and scores_s5.parquet (from drive_cycles.py)
and writes reports/figures/voltage_{TEMP}degC.png: one figure per
temperature, one panel per profile.  At 25 degC the highway cycle is in two
files (HWFTa, HWFTb); its panel shows them one after the other.  Rows are
plotted every PLOT_EVERY rows (0.1 s logging), which does not change the
look at this scale.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import polars as pl

from ecm_hppc_granularity import data
from ecm_hppc_granularity.plots import GRID, INK, MUTED, TEMP_ORDER

ROOT = Path(__file__).resolve().parents[1]
DRIVE = ROOT / "data" / "drive"
PROFILES = ("UDDS", "LA92", "NN", "US06", "HWFET")
PROFILES += tuple(f"Cycle_{k}" for k in range(1, 5))
MODEL = "#2a78d6"  # categorical slot 1 of the dataviz default palette
PLOT_EVERY = 10


def rows() -> pl.DataFrame:
    """Each simulated row with its measured voltage and its profile."""
    # The simulation holds the last rows of each log, in the same order, so
    # rows are matched by their position from the log end (some times repeat).
    from_end = pl.int_range(pl.len(), 0, -1).over("source_file").alias("from_end")
    key = ["source_file", "from_end"]
    return (
        pl.read_parquet(DRIVE / "sim_s5.parquet")
        .with_columns(from_end)
        .join(
            data.load_validation()
            .select(pl.col("source_file").cast(pl.String), "Voltage")
            .with_columns(from_end),
            on=key,
        )
        .join(
            pl.read_parquet(DRIVE / "scores_s5.parquet").select(
                "source_file", "temp_degc", "cycle", "rms_mv"
            ),
            on="source_file",
        )
        .with_columns(pl.col("cycle").str.replace(r"^HWFT[ab]$", "HWFET"))
        .sort("source_file", "from_end", descending=[False, True])
    )


def main() -> None:
    table = rows()
    out_dir = ROOT / "reports" / "figures"
    for temp in TEMP_ORDER:
        fig, axes = plt.subplots(3, 3, figsize=(15, 10))
        for ax, profile in zip(axes.ravel(), PROFILES, strict=True):
            part = table.filter(
                (pl.col("temp_degc") == temp) & (pl.col("cycle") == profile)
            )
            ax.grid(True, color=GRID, lw=0.8)
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
            for side in ("left", "bottom"):
                ax.spines[side].set_color(MUTED)
            ax.tick_params(colors=MUTED, labelsize=8)
            if part.is_empty():
                ax.axis("off")
                ax.set_title(f"{profile}: no score", color=MUTED, fontsize=10)
                ax.text(
                    0.5,
                    0.5,
                    "No rest data found before start of drive cycle",
                    ha="center",
                    va="center",
                    transform=ax.transAxes,
                    color=MUTED,
                )
                continue
            offset_h, rms = 0.0, []
            for (_,), log in part.group_by("source_file", maintain_order=True):
                t_h = (log["Time"] - log["Time"][0]) / 3600 + offset_h
                every = slice(None, None, PLOT_EVERY)
                ax.plot(t_h[every], log["Voltage"][every], color=INK, lw=0.8)
                ax.plot(
                    t_h[every], log["simulated"][every], color=MODEL, lw=0.8, alpha=0.75
                )
                offset_h = t_h[-1]
                rms.append(f"{log['rms_mv'][0]:.1f}")
            ax.set_title(f"{profile}: RMS {' / '.join(rms)} mV", color=INK, fontsize=10)
        for ax in axes[-1]:
            ax.set_xlabel("time (h)", color=INK, fontsize=9)
        for ax in axes[:, 0]:
            ax.set_ylabel("voltage (V)", color=INK, fontsize=9)
        axes[0, 0].plot([], [], color=INK, label="measured")
        axes[0, 0].plot([], [], color=MODEL, label="model (5 % granularity)")
        axes[0, 0].legend(frameon=False, labelcolor=INK, fontsize=8, loc="lower left")
        fig.suptitle(
            f"Drive cycles at {temp} °C: measured and modeled voltage",
            x=0.01,
            ha="left",
            color=INK,
            fontsize=12,
        )
        fig.tight_layout()
        out = out_dir / f"voltage_{temp}degC.png"
        fig.savefig(out, dpi=100)
        plt.close(fig)
        print(f"wrote {out}")


if __name__ == "__main__":
    main()
