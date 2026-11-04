"""Scores of the lambda cross-validation, as tables and reports/figures/lambda_cv.png.

Reads data/cv/*.pkl from scripts/lambda_cv.py.  Score = sqrt(mean over the
removed pulses of (MSE_pulse + MSE_rest) / 2): each pulse counts once, and its
pulse and rest count equally, as in the fit cost.  A lambda value is shown
only when all its folds are done.
"""

import pickle
from pathlib import Path

import matplotlib.pyplot as plt
import polars as pl
from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator, ScalarFormatter

ROOT = Path(__file__).resolve().parents[1]
CHOSEN_SOC, CHOSEN_T = 3e-2, 1e-6
N_REMOVED = 46  # inner 1 C pulses, all 4 folds
INK, MUTED, GRID, SERIES = "#0b0b0b", "#52514e", "#e4e3df", "#2a78d6"


def load() -> pl.DataFrame:
    held = []
    for path in sorted((ROOT / "data" / "cv").glob("*.pkl")):
        with open(path, "rb") as f:
            run = pickle.load(f)
        held.append(
            run["held"].with_columns(
                pl.lit(run["lambda_soc"]).alias("lambda_soc"),
                pl.lit(run["lambda_t"]).alias("lambda_t"),
            )
        )
    return pl.concat(held).with_columns(
        ((pl.col("mse_pulse") + pl.col("mse_rest")) / 2).alias("mse")
    )


def scores(held: pl.DataFrame, by: str) -> pl.DataFrame:
    return (
        held.group_by(by)
        .agg(
            pl.len().alias("pulses"),
            pl.col("mse").mean().sqrt().alias("score_mv"),
            pl.col("mse_pulse").mean().sqrt().alias("pulse_mv"),
            pl.col("mse_rest").mean().sqrt().alias("rest_mv"),
            pl.col("mse").sqrt().max().alias("worst_mv"),
        )
        .filter(pl.col("pulses") == N_REMOVED)
        .sort(by)
    )


def by_temperature(held: pl.DataFrame, by: str) -> pl.DataFrame:
    return (
        held.group_by(by, "temp_degc")
        .agg(pl.col("mse").mean().sqrt())
        .pivot(on="temp_degc", index=by, values="mse", sort_columns=True)
        .sort(by)
    )


def plot(panels: list[tuple[pl.DataFrame, str, float, str, str]], out: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
    for ax, (s, col, chosen, name, fixed) in zip(axes, panels, strict=True):
        ax.plot(
            s[col],
            s["score_mv"],
            color=SERIES,
            lw=2,
            marker="o",
            ms=7,
            mec="white",
            mew=1.5,
            zorder=3,
        )
        c = s.filter(pl.col(col) == chosen)
        if len(c):
            x, y = c[col][0], c["score_mv"][0]
            ax.plot(x, y, "o", ms=12, mfc="none", mec=INK, mew=1.5, zorder=4)
            ax.annotate(
                f"chosen\n{y:.1f} mV",
                (x, y),
                xytext=(0, 18),
                textcoords="offset points",
                ha="center",
                va="bottom",
                color=INK,
                fontsize=9,
            )
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.yaxis.set_major_locator(FixedLocator([5, 7, 10, 20, 30, 50, 70]))
        ax.yaxis.set_major_formatter(ScalarFormatter())
        ax.yaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.set_ylim(5, 90)
        ax.set_xlabel(name, color=INK)
        ax.set_title(f"Score vs {name}  ({fixed})", color=INK, fontsize=11, loc="left")
        ax.grid(True, color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(MUTED)
        ax.tick_params(colors=MUTED)
    axes[0].set_ylabel("Score on removed pulses (mV, log)", color=INK)
    fig.suptitle(
        f"1 C, 4-fold CV over inner SOC levels, {N_REMOVED} removed pulses",
        x=0.01,
        ha="left",
        color=MUTED,
        fontsize=9,
    )
    fig.tight_layout()
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150)


def main() -> None:
    held = load()
    soc = held.filter(pl.col("lambda_t") == CHOSEN_T)
    temp = held.filter(pl.col("lambda_soc") == CHOSEN_SOC)
    pl.Config.set_tbl_rows(50)
    pl.Config.set_fmt_float("full")
    for name, part, by in (
        ("lambda_SOC", soc, "lambda_soc"),
        ("lambda_T", temp, "lambda_t"),
    ):
        print(
            f"{name}:",
            scores(part, by).with_columns(pl.selectors.ends_with("_mv").round(2)),
        )
        print(
            "score by temperature (mV):",
            by_temperature(part, by).with_columns(
                pl.selectors.numeric().exclude(by).round(2)
            ),
        )
    plot(
        [
            (
                scores(soc, "lambda_soc"),
                "lambda_soc",
                CHOSEN_SOC,
                r"$\lambda_{SOC}$",
                r"$\lambda_T = 10^{-6}$",
            ),
            (
                scores(temp, "lambda_t"),
                "lambda_t",
                CHOSEN_T,
                r"$\lambda_T$",
                r"$\lambda_{SOC} = 3\times10^{-2}$",
            ),
        ],
        ROOT / "reports" / "figures" / "lambda_cv.png",
    )


if __name__ == "__main__":
    main()
