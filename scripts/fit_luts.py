"""Fit the final LUT of one C-rate, with its qualified pulses and the step-downs.

Usage: python scripts/fit_luts.py C_RATE [GRANULARITY] [--no-step-down-factor]
       [--lambda-t VALUE]

GRANULARITY is the HPPC granularity, the SOC spacing of the pulse levels, in
percent (5 = all levels, as tested; 10; 20): only the pulses at the levels of
that granularity are used.  The step-down
discharges between the pulse sets (0.87 A for up to 18 min, then 30 min of
rest) join the fit as windows of their own, so the slow branch also sees a
sustained current.  A step-down is used only when:

* it follows a pulse set of the granularity (a coarse test does not see the
  levels it skipped; its step-downs are shorter than in a real coarse test);
* it ends at or above the lowest used pulse of this C-rate at its
  temperature.  The step-downs are logged every 60 s, so they cannot split
  their voltage loss between R0, R1 and R2: only the pulses can, and below
  them the split is free (it gave R0 > 0.4 ohm at 10 degC, SOC 0.14).

The step-downs are at 0.87 A, below the lowest pulse current (1.45 A), but
they join the fits of all C-rates.  R0 + R1 falls as the current rises, so in
a high C-rate fit the fast resistances are too small for a step-down, and R2
takes the missing loss.  So in the step-down rows, log R0 and log R1 get a
fixed shift: log(R0 + R1) at the step-down current minus log(R0 + R1) at the
fit's pulse current, from the LUTs fitted without it (same granularity).  Along the
current, log(R0 + R1) is linear in I through the pulse currents, and
continues below 1.45 A along the 0.5-1 C line.

So the LUTs take two passes per granularity:

1. ``--no-step-down-factor``: the same fit without the shift, for all four
   C-rates.  Writes data/luts/no_step_down_factor/.
2. Without the flag: the shift comes from those four LUTs.  Writes
   data/luts/.

``--lambda-t VALUE`` replaces lambda_T, to check how much the parameters
depend on it.  The LUT then goes to data/luts/lambda_t_check/{VALUE}/, so it
does not replace a final LUT.

Uses the smoothing weights from the cross-validation
(reports/ecm_parameterization.md#smoothing).  Writes {C_RATE}C.pkl (with _s{GRANULARITY}
added when the granularity is not 5 %): the Lut and the FitDiagnostics.  One fit peaks at about 6 GB, so fit one LUT at a time.
"""

import pickle
import sys
import time
from pathlib import Path

import numpy as np
import polars as pl

from ecm_hppc_granularity import data, fit_ecm
from ecm_hppc_granularity.hppc_study import (
    C_RATES,
    levels,
    load_luts,
    on_granularity,
    pulse_currents,
)

#: lambda_SOC by granularity, from the cross-validation at 1 C.
LAMBDA_SOC = {5: 3e-4, 10: 3e-3, 20: 1e-3}
LAMBDA_T = 5e-4
OUT_DIR = Path(__file__).resolve().parents[1] / "data" / "luts"
NO_FACTOR_DIR = OUT_DIR / "no_step_down_factor"


def fast_factor(windows: pl.DataFrame, c_rate: float, granularity: int) -> pl.Series:
    """log_fast_factor of each step-down row (see the module docstring)."""
    try:
        luts = load_luts(granularity, NO_FACTOR_DIR)
    except FileNotFoundError as error:
        raise SystemExit(
            f"{error}  Run the --no-step-down-factor fits first."
        ) from None
    by_rate = pulse_currents()
    currents = np.array([by_rate[c] for c in C_RATES])
    soc = windows["soc"].to_numpy()
    temp = windows["Battery_Temp_degC"].to_numpy()
    log_fast = np.array(
        [np.log(p["r0"] + p["r"][0]) for p in (lut.at(soc, temp) for lut in luts)]
    )  # (current, row)
    # The step-down current of each window: the median of its discharge rows.
    amps = (
        windows.select(
            pl.col("Current").filter(pl.col("on")).abs().median().over("pulse_id")
        )
        .to_series()
        .to_numpy()
    )
    k = np.clip(np.searchsorted(currents, amps, side="right") - 1, 0, len(currents) - 2)
    w = (amps - currents[k]) / (currents[k + 1] - currents[k])  # < 0: below 1.45 A
    rows = np.arange(len(soc))
    at_step_down = (1 - w) * log_fast[k, rows] + w * log_fast[k + 1, rows]
    return pl.Series("log_fast_factor", at_step_down - log_fast[C_RATES.index(c_rate)])


def step_downs(
    frame: pl.DataFrame,
    labeled: pl.DataFrame,
    c_rate: float,
    granularity: int,
    factor: bool = True,
) -> pl.DataFrame:
    """The step-down windows this fit uses, with ``c_rate`` set to the fit's."""
    capacity_ah = data.load_manifest()["capacity_ah"][0]
    windows = fit_ecm.step_down_windows(frame, data.step_down_logs(), capacity_ah)
    key = ["source_file", "pulse_id"]
    # The level of each pulse set, by the start time of its pulses.
    sets = (
        levels(labeled)
        .join(
            labeled.filter(pl.col("on"))
            .group_by(key)
            .agg(pl.col("Time").min().alias("start")),
            on=key,
        )
        .sort("start")
    )
    lowest = (
        sets.filter((pl.col("c_rate") == c_rate) & on_granularity(granularity))
        .group_by("temp_degc")
        .agg(pl.col("soc").min().alias("lowest"))
    )
    summary = (
        windows.group_by(key, maintain_order=True)
        .agg(
            pl.col("temp_degc").first(),
            pl.col("Time").first().alias("start"),
            pl.col("soc").min().alias("end"),
        )
        .sort("start")
        # The pulse set just before each step-down.
        .join_asof(
            sets.select("source_file", "start", "level"),
            on="start",
            by="source_file",
            strategy="backward",
            check_sortedness=False,  # sorted by start above
        )
        .join(lowest, on="temp_degc")
        # The step-down ending at the lowest pulse differs from it by rounding.
        .filter(
            on_granularity(granularity) & (pl.col("end") >= pl.col("lowest") - 1e-9)
        )
    )
    windows = windows.join(summary.select(key), on=key, how="semi")
    windows = windows.with_columns(pl.lit(c_rate).alias("c_rate"))
    if not factor:
        return windows.with_columns(pl.lit(0.0).alias("log_fast_factor"))
    return windows.with_columns(fast_factor(windows, c_rate, granularity))


def main(
    c_rate: float, granularity: int, factor: bool, lambda_t: float = LAMBDA_T
) -> None:
    frame = data.load_fit()
    labeled = fit_ecm.label_pulses(
        frame, capacity_ah=data.load_manifest()["capacity_ah"][0]
    )
    used = levels(labeled).filter(on_granularity(granularity))
    windows = step_downs(frame, labeled, c_rate, granularity, factor)
    labeled = pl.concat(
        [
            labeled.join(
                used.select("source_file", "pulse_id"),
                on=["source_file", "pulse_id"],
                how="semi",
            ),
            windows,
        ],
        how="diagonal_relaxed",
    )
    start = time.time()
    lut, diag = fit_ecm.fit_lut(
        labeled, data.c20_ocv_curve(), c_rate, LAMBDA_SOC[granularity], lambda_t
    )
    fit_s = time.time() - start
    out_dir = OUT_DIR if factor else NO_FACTOR_DIR
    if lambda_t != LAMBDA_T:
        out_dir = OUT_DIR / "lambda_t_check" / f"{lambda_t:g}"
    out_dir.mkdir(parents=True, exist_ok=True)
    suffix = "" if granularity == 5 else f"_s{granularity}"
    with open(out_dir / f"{c_rate:g}C{suffix}.pkl", "wb") as f:
        pickle.dump({"lut": lut, "diagnostics": diag, "fit_s": fit_s}, f)
    n_step_downs = windows.select("source_file", "pulse_id").n_unique()
    print(
        f"{c_rate:g} C, {granularity} % granularity: {diag.status}, "
        f"{diag.iterations} it, {fit_s:.0f} s, "
        f"{len(diag.pulses) - n_step_downs} pulses + {n_step_downs} step-downs, "
        f"nodes at bound {diag.nodes_at_bound}, "
        f"step-down fast factor {np.exp(windows['log_fast_factor']).median():.2f} "
        f"(median)",
        flush=True,
    )


if __name__ == "__main__":
    flag = "--no-step-down-factor"
    args = [a for a in sys.argv[1:] if a != flag]
    lambda_t = LAMBDA_T
    if "--lambda-t" in args:
        k = args.index("--lambda-t")
        lambda_t = float(args[k + 1])
        del args[k : k + 2]
    main(
        float(args[0]),
        int(args[1]) if len(args) > 1 else 5,
        flag not in sys.argv,
        lambda_t,
    )
