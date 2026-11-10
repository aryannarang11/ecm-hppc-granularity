"""The drive-cycle error of each profile, by test step: the main study figure.

Usage: python scripts/drive_cycle_figure.py

Reads data/drive/scores_s5.parquet and sim_s{5,10,20}.parquet (from
drive_cycles.py) and writes reports/figures/drive_cycle_errors.png: one panel
per temperature, one bar group per profile, one bar per test step.

Each bar has two parts.  The solid part is the RMS error over the rows inside
the data: the LUTs that the row uses (at its current, as in drive_cycles.py)
have pulses at or below its SOC.  The limits are those of the 20 % step, the
highest, for all three steps, so all steps get scores on the same rows.  The
hatched part goes up to the RMS error over the whole cycle.

A profile with more than one file at a temperature (HWFTa and HWFTb at
25 degC) shows the mean of its files.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import polars as pl
from lambda_cv import levels, on_test_step
from param_vs_current import C_RATES, pulse_currents

from battery_sandbox import data, fit_ecm

ROOT = Path(__file__).resolve().parents[1]
TEST_STEPS = (5, 10, 20)
TEMPS = (25, 10, 0, -10, -20)
PROFILES = ("UDDS", "LA92", "NN", "US06", "HWFET")
PROFILES += tuple(f"Cycle_{k}" for k in range(1, 5))
#: The test step whose pulse limits set the mask for all steps.
MASK_STEP = 20
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
#: Ordinal steps 250 / 450 / 650 of the dataviz blue ramp: finer step, lighter.
STEP_COLOR = {5: "#86b6ef", 10: "#2a78d6", 20: "#104281"}


def lowest_pulse(test_step: int) -> dict[tuple[int, float], float]:
    """Lowest used pulse SOC, by temperature and C-rate."""
    labeled = fit_ecm.label_pulses(
        data.load_fit(), capacity_ah=data.load_manifest()["capacity_ah"][0]
    )
    used = levels(labeled).filter(on_test_step(test_step))
    rows = used.group_by("temp_degc", "c_rate").agg(pl.col("soc").min()).iter_rows()
    return {(t, c): soc for t, c, soc in rows}


def in_data(
    soc: np.ndarray, current: np.ndarray, temp: int, currents: np.ndarray, lowest
) -> np.ndarray:
    """True where the LUTs that a row uses have pulses at or below its SOC.

    A C-rate with no pulses at the temperature has no data (limit 1.0).
    """
    i = np.clip(np.abs(current), currents[0], currents[-1])
    k = np.clip(np.searchsorted(currents, i, side="right") - 1, 0, len(currents) - 2)
    weight = (i - currents[k]) / (currents[k + 1] - currents[k])
    limit = np.array([lowest.get((temp, c), 1.0) for c in C_RATES])
    need = np.where(weight > 0, np.maximum(limit[k], limit[k + 1]), limit[k])
    return soc >= need


def scores() -> pl.DataFrame:
    """Mean RMS error (mV) by test step, temperature and profile.

    ``rms_mv`` over the whole cycle, ``rms_in_mv`` over the rows in the data.
    """
    capacity_ah = data.load_manifest()["capacity_ah"][0]
    by_rate = pulse_currents()
    currents = np.array([by_rate[c] for c in C_RATES])
    lowest = lowest_pulse(MASK_STEP)
    # The simulations hold the last rows of each log, in the same order, so
    # rows are matched by their position from the log end (some times repeat).
    from_end = pl.int_range(pl.len(), 0, -1).over("source_file").alias("from_end")
    sims = [
        pl.read_parquet(ROOT / "data" / "drive" / f"sim_s{s}.parquet")
        .with_columns(from_end)
        .rename({"simulated": f"sim_{s}"})
        for s in TEST_STEPS
    ]
    key = ["source_file", "from_end"]
    rows = (
        sims[0]
        .join(sims[1].drop("Time"), on=key)
        .join(sims[2].drop("Time"), on=key)
        .join(
            data.load_validation()
            .select(pl.col("source_file").cast(pl.String), "Current", "Voltage", "Ah")
            .with_columns(from_end),
            on=key,
        )
        .join(
            pl.read_parquet(ROOT / "data" / "drive" / "scores_s5.parquet").select(
                "source_file", "temp_degc", "cycle", "soc_start"
            ),
            on="source_file",
        )
        .sort("source_file", "from_end", descending=[False, True])
        .with_columns(
            pl.col("soc_start")
            + (pl.col("Ah") - pl.col("Ah").first().over("source_file")) / capacity_ah
        )
    )
    out = []
    for _, log in rows.group_by("source_file"):
        mask = in_data(
            log["soc_start"].to_numpy(),
            log["Current"].to_numpy(),
            log["temp_degc"][0],
            currents,
            lowest,
        )
        for step in TEST_STEPS:
            e = 1000 * (log[f"sim_{step}"] - log["Voltage"]).to_numpy()
            out.append(
                {
                    "step": step,
                    "temp_degc": log["temp_degc"][0],
                    "cycle": log["cycle"][0],
                    "rms_mv": float(np.sqrt(np.mean(e**2))),
                    "rms_in_mv": float(np.sqrt(np.mean(e[mask] ** 2))),
                    "share_in": float(mask.mean()),
                }
            )
    return (
        pl.DataFrame(out)
        .with_columns(pl.col("cycle").str.replace(r"^HWFT[ab]$", "HWFET"))
        .group_by("step", "temp_degc", "cycle")
        .agg(pl.col("rms_mv", "rms_in_mv", "share_in").mean())
    )


def main() -> None:
    table = scores()
    rms, rms_in = {}, {}
    for r in table.iter_rows(named=True):
        rms[r["step"], r["temp_degc"], r["cycle"]] = r["rms_mv"]
        rms_in[r["step"], r["temp_degc"], r["cycle"]] = r["rms_in_mv"]
    x = np.arange(len(PROFILES))
    width = 0.26
    fig, axes = plt.subplots(len(TEMPS), 1, figsize=(10, 12), sharex=True)
    for ax, temp in zip(axes, TEMPS, strict=True):
        for k, step in enumerate(TEST_STEPS):
            whole = np.array([rms.get((step, temp, p), np.nan) for p in PROFILES])
            inside = np.array([rms_in.get((step, temp, p), np.nan) for p in PROFILES])
            at = x + (k - 1) * width
            ax.bar(
                at,
                inside,
                width * 0.92,  # a small surface gap between bars
                color=STEP_COLOR[step],
                edgecolor=STEP_COLOR[step],  # the same outline as the hatched part
                lw=0.8,
                label=f"{step} % step",
            )
            # The whole-cycle error, as a hatched extension (or a line, if lower).
            ax.bar(
                at,
                np.clip(whole - inside, 0, None),
                width * 0.92,
                bottom=inside,
                color="none",
                edgecolor=STEP_COLOR[step],
                hatch="////",
                lw=0.8,
                label="whole cycle" if k == len(TEST_STEPS) - 1 else None,
            )
            lower = whole < inside
            ax.hlines(
                whole[lower],
                at[lower] - 0.46 * width,
                at[lower] + 0.46 * width,
                color="white",
                lw=1.5,
            )
        top = ax.get_ylim()[1]
        for i, p in enumerate(PROFILES):
            if all(np.isnan(rms.get((s, temp, p), np.nan)) for s in TEST_STEPS):
                ax.text(i, 0.04 * top, "no score", ha="center", color=MUTED, fontsize=8)
        ax.set_title(f"{temp} °C", loc="left", color=INK, fontsize=11)
        ax.set_ylabel("RMS error (mV)", color=INK)
        ax.grid(True, axis="y", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(MUTED)
        ax.tick_params(colors=MUTED, labelsize=9)
    axes[0].legend(
        frameon=False, labelcolor=INK, fontsize=9, ncols=4, loc="upper center"
    )
    axes[-1].set_xticks(x, PROFILES)
    fig.suptitle(
        "Drive-cycle voltage error by HPPC test step.  Solid: rows inside the pulse "
        "data of the 20 % step LUTs.  Hatched: up to the whole cycle\n"
        "(a white line in the bar: the whole cycle is lower).",
        x=0.01,
        ha="left",
        color=MUTED,
        fontsize=10,
    )
    fig.tight_layout()
    out = ROOT / "reports" / "figures" / "drive_cycle_errors.png"
    fig.savefig(out, dpi=150)
    print(f"wrote {out}")
    print(
        "mean over profiles, mV (whole cycle / in the data):",
        table.group_by("step", "temp_degc")
        .agg(
            pl.format(
                "{} / {}", *(pl.col(c).mean().round(1) for c in ("rms_mv", "rms_in_mv"))
            ).alias("rms")
        )
        .pivot(on="temp_degc", index="step", values="rms", sort_columns=True)
        .sort("step"),
    )


if __name__ == "__main__":
    main()
