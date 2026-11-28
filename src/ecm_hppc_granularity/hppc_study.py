"""Shared settings and helpers of the HPPC granularity study (the scripts in scripts/)."""

from __future__ import annotations

import pickle
from pathlib import Path

import polars as pl

from ecm_hppc_granularity import data, fit_ecm

#: The protocol SOC levels of the pulse sets, in test order.  The measured
#: SOC moves away from them (0.079 for 0.05), so a pulse gets its level from
#: its place in the test, not from its SOC.
TEST_LEVELS = (1.0, 0.95, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.25, 0.2, 0.15, 0.1, 0.05)
#: The HPPC granularities of the study: the SOC spacing of the pulse levels, in
#: percent (5 = all levels, as tested).
GRANULARITIES = (5, 10, 20)
#: The C-rates with a LUT: the measured pulse currents over the C/20 capacity.
#: The 5.8 C pulse is left out: only a 60 s rest follows it.
C_RATES = (0.5, 1.0, 1.9, 3.9)
#: A row with |Current| above this is a load row (rest rows log 0 A).
LOAD_A = 0.05


def labeled_pulses() -> pl.DataFrame:
    """The HPPC fit rows, labeled by ``fit_ecm.label_pulses``."""
    return fit_ecm.label_pulses(
        data.load_fit(), capacity_ah=data.load_manifest()["capacity_ah"][0]
    )


def levels(labeled: pl.DataFrame) -> pl.DataFrame:
    """One row per qualified pulse at any C-rate, with its protocol ``level``.

    The pulses of a test are numbered into pulse sets, in test order: a new
    set starts where the SOC falls by more than 0.02 from the pulse before.
    Set k is at TEST_LEVELS[k].
    """
    return (
        labeled.filter(pl.col("pulse_id").is_not_null())
        .group_by("temp_degc", "source_file", "pulse_id", "c_rate")
        .agg(pl.col("soc").first(), pl.col("qualified").first())
        .sort("source_file", "pulse_id")
        .with_columns(
            (pl.col("soc").diff() < -0.02)
            .fill_null(False)
            .cum_sum()
            .over("source_file")
            .replace_strict(dict(enumerate(TEST_LEVELS)))
            .alias("level")
        )
        .filter(pl.col("qualified"))
        .drop("qualified")
    )


def on_granularity(granularity: int) -> pl.Expr:
    """True for the rows of ``levels`` whose level is a multiple of the granularity."""
    return (pl.col("level") * 100).round() % granularity == 0


def pulse_currents() -> dict[float, float]:
    """Median |current| of the qualified pulse rows, by C-rate, in A."""
    rows = (
        labeled_pulses()
        .filter(pl.col("on") & pl.col("qualified"))
        .group_by("c_rate")
        .agg(pl.col("Current").abs().median())
    )
    return dict(rows.iter_rows())


def lowest_pulse(granularity: int) -> dict[tuple[int, float], float]:
    """Lowest used pulse SOC, by temperature and C-rate."""
    used = levels(labeled_pulses()).filter(on_granularity(granularity))
    rows = used.group_by("temp_degc", "c_rate").agg(pl.col("soc").min()).iter_rows()
    return {(t, c): soc for t, c, soc in rows}


def luts_dir() -> Path:
    """The folder of the fitted LUTs, ``data/luts``."""
    return data.data_root().parent / "luts"


def load_luts(granularity: int, folder: Path | None = None) -> list[fit_ecm.Lut]:
    """The LUTs of one granularity, one per C-rate in C_RATES order."""
    folder = folder if folder is not None else luts_dir()
    suffix = "" if granularity == 5 else f"_s{granularity}"
    luts = []
    for c_rate in C_RATES:
        path = folder / f"{c_rate:g}C{suffix}.pkl"
        if not path.exists():
            raise FileNotFoundError(f"{path} is missing: fit it with fit_luts.py.")
        with open(path, "rb") as f:
            luts.append(pickle.load(f)["lut"])
    return luts
