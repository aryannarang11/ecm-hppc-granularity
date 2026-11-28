"""Scores of the lambda cross-validation, as tables and two plots.

reports/figures/lambda_cv.png: lambda_SOC and lambda_T, 5 % granularity.
reports/figures/granularity_cv.png: lambda_SOC for each HPPC granularity.

Reads data/cv/*.pkl from scripts/lambda_cv.py.  Score = sqrt(mean over the
removed pulses of (MSE_pulse + MSE_rest) / 2): each pulse counts once, and its
pulse and rest count equally, as in the fit cost.  The SOC folds and the
temperature folds are scored apart.  Only the runs with 5 % SOC nodes are shown
(older runs also tried 1 % and 2 %).
A lambda value is shown only when all its folds are done.
"""

import pickle
from pathlib import Path

import matplotlib.pyplot as plt
import polars as pl
from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator, ScalarFormatter

ROOT = Path(__file__).resolve().parents[1]
CHOSEN_SOC, CHOSEN_T, CHOSEN_STEP = 3e-4, 5e-4, 5
#: Chosen lambda_SOC by granularity (SOC % between pulse levels), as in
#: scripts/fit_luts.py.  Older CV runs store the granularity as "test_step".
CHOSEN_SOC_BY_GRANULARITY = {5: 3e-4, 10: 3e-3, 20: 1e-3}
#: Folds by kind; at 20 % granularity fold 3 is empty.
N_FOLDS = {"soc": 4, "temp": 3, "soc20": 3}
INK, MUTED, GRID, SERIES = "#0b0b0b", "#52514e", "#e4e3df", "#2a78d6"
#: Categorical slots 1 to 3 of the dataviz default palette, with a marker each.
GRANULARITY_STYLE = {
    5: ("5 %", "#2a78d6", "o"),
    10: ("10 %", "#eb6834", "s"),
    20: ("20 %", "#1baf7a", "^"),
}


def load() -> pl.DataFrame:
    held = []
    for path in sorted((ROOT / "data" / "cv").glob("*.pkl")):
        with open(path, "rb") as f:
            run = pickle.load(f)
        held.append(
            run["held"].with_columns(
                pl.lit(run["lambda_soc"]).alias("lambda_soc"),
                pl.lit(run["lambda_t"]).alias("lambda_t"),
                pl.lit(str(run["fold"])).alias("fold"),
                pl.lit(run.get("soc_step", 1)).alias("soc_step"),
                pl.lit(run.get("granularity", run.get("test_step", 5))).alias(
                    "granularity"
                ),
                pl.lit("temp" if str(run["fold"]).startswith("T") else "soc").alias(
                    "kind"
                ),
            )
        )
    return pl.concat(held).with_columns(
        ((pl.col("mse_pulse") + pl.col("mse_rest")) / 2).alias("mse")
    )


def scores(held: pl.DataFrame, by: str) -> pl.DataFrame:
    """One row per lambda value of one kind of fold, when all its folds are done."""
    return (
        held.group_by(by)
        .agg(
            pl.len().alias("pulses"),
            pl.col("fold").n_unique().alias("folds"),
            pl.col("mse").mean().sqrt().alias("score_mv"),
            pl.col("mse_pulse").mean().sqrt().alias("pulse_mv"),
            pl.col("mse_rest").mean().sqrt().alias("rest_mv"),
            pl.col("mse").sqrt().max().alias("worst_mv"),
        )
        .filter(pl.col("folds") == N_FOLDS[n_folds_key(held)])
        .sort(by)
    )


def n_folds_key(held: pl.DataFrame) -> str:
    kind = held["kind"][0]
    return kind + ("20" if kind == "soc" and held["granularity"][0] == 20 else "")


def style_axis(ax: plt.Axes, values: pl.Series) -> None:
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(
        FixedLocator([2, 3, 5, 7, 10, 20, 30, 50, 70, 100, 200, 300])
    )
    ax.yaxis.set_major_formatter(ScalarFormatter())
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_ylim(values.min() / 1.3, values.max() * 1.3)
    ax.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(MUTED)
    ax.tick_params(colors=MUTED)


def plot_granularities(soc: pl.DataFrame, out: Path) -> None:
    """lambda_SOC score curves of all granularities on one axis, chosen values ringed."""
    fig, ax = plt.subplots(figsize=(7, 4.5))
    curves = {
        g: scores(soc.filter(pl.col("granularity") == g), "lambda_soc")
        for g in GRANULARITY_STYLE
    }
    for g, s in curves.items():
        name, color, marker = GRANULARITY_STYLE[g]
        ax.plot(
            s["lambda_soc"],
            s["score_mv"],
            color=color,
            lw=2,
            marker=marker,
            ms=8,
            mec="white",
            mew=1.5,
            zorder=3,
            label=f"{name} ({s['pulses'].max()} removed pulses)",
        )
        c = s.filter(pl.col("lambda_soc") == CHOSEN_SOC_BY_GRANULARITY[g])
        x, y = c["lambda_soc"][0], c["score_mv"][0]
        ax.plot(x, y, "o", ms=14, mfc="none", mec=INK, mew=1.5, zorder=4)
        ax.annotate(
            f"{y:.1f} mV",
            (x, y),
            xytext=(0, -20),
            textcoords="offset points",
            ha="center",
            va="top",
            color=INK,
            fontsize=9,
        )
    values = pl.concat([s["score_mv"] for s in curves.values()])
    style_axis(ax, values)
    ax.set_ylim(bottom=values.min() / 1.6)  # room for the labels below the rings
    ax.set_xlabel(r"$\lambda_{SOC}$", color=INK)
    ax.set_ylabel("Score on removed pulses (mV, log)", color=INK)
    ax.set_title(
        f"SOC folds by granularity, $\\lambda_T$ = {CHOSEN_T:g}; ring = chosen",
        color=INK,
        fontsize=11,
        loc="left",
    )
    ax.legend(frameon=False, labelcolor=INK, fontsize=9, loc="upper right")
    fig.suptitle(
        f"1 C cross-validation, {CHOSEN_STEP} % SOC nodes: score on the removed pulses",
        x=0.01,
        ha="left",
        color=MUTED,
        fontsize=9,
    )
    fig.tight_layout()
    fig.savefig(out, dpi=150)


def by_temperature(held: pl.DataFrame, by: str) -> pl.DataFrame:
    return (
        held.group_by(by, "temp_degc")
        .agg(pl.col("mse").mean().sqrt())
        .pivot(on="temp_degc", index=by, values="mse", sort_columns=True)
        .sort(by)
    )


def plot(panels: list[tuple[pl.DataFrame, str, float, str, str]], out: Path) -> None:
    fig, axes = plt.subplots(1, len(panels), figsize=(5 * len(panels), 4), sharey=True)
    values = pl.concat([s.select("score_mv") for s, *_ in panels])["score_mv"]
    for ax, (s, col, chosen, name, title) in zip(axes, panels, strict=True):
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
        style_axis(ax, values)
        ax.set_xlabel(name, color=INK)
        ax.set_title(title, color=INK, fontsize=11, loc="left")
    axes[0].set_ylabel("Score on removed pulses (mV, log)", color=INK)
    fig.suptitle(
        f"1 C cross-validation, {CHOSEN_STEP} % SOC nodes: score on the removed pulses",
        x=0.01,
        ha="left",
        color=MUTED,
        fontsize=9,
    )
    fig.tight_layout()
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150)


def main() -> None:
    held = load().filter(pl.col("soc_step") == CHOSEN_STEP)
    all_granularities = held.filter(
        (pl.col("kind") == "soc") & (pl.col("lambda_t") == CHOSEN_T)
    )
    held = held.filter(pl.col("granularity") == 5)
    soc = held.filter((pl.col("kind") == "soc") & (pl.col("lambda_t") == CHOSEN_T))
    temp = held.filter(
        (pl.col("kind") == "temp") & (pl.col("lambda_soc") == CHOSEN_SOC)
    )
    pl.Config.set_tbl_rows(50)
    pl.Config.set_fmt_float("full")
    for name, part, by in (
        (f"lambda_SOC, SOC folds, lambda_T {CHOSEN_T:g}", soc, "lambda_soc"),
        (f"lambda_T, temperature folds, lambda_SOC {CHOSEN_SOC:g}", temp, "lambda_t"),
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
                f"SOC folds, $\\lambda_T$ = {CHOSEN_T:g}",
            ),
            (
                scores(temp, "lambda_t"),
                "lambda_t",
                CHOSEN_T,
                r"$\lambda_T$",
                f"temperature folds, $\\lambda_{{SOC}}$ = {CHOSEN_SOC:g}",
            ),
        ],
        ROOT / "reports" / "figures" / "lambda_cv.png",
    )
    plot_granularities(
        all_granularities, ROOT / "reports" / "figures" / "granularity_cv.png"
    )


if __name__ == "__main__":
    main()
