"""Tests for filename parsing, file discovery, and processed file integrity.

Every assert statement carries a message that explains how to fix a fail if observed.
"""

from __future__ import annotations

from pathlib import Path

import polars as pl
import pytest

from ecm_hppc_granularity import data

TEMPERATURES = (-20, -10, 0, 10, 25)

# 5 temperatures x 9 standard cycles, and 25 degC logged the highway cycle in
# two parts (HWFTa, HWFTb) instead of one, which is the 46th.
EXPECTED_HOLDOUT_LOGS = 46
EXPECTED_FIT_LOGS = 5
EXPECTED_SPLIT_ONLY_LOGS = 26
EXPECTED_FIT_ROWS = 407_580
EXPECTED_VALIDATION_ROWS = 3_751_554


# File-name parsing.  No data needed. This just ensures that the cycle name is picked up correctly.
@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("03-20-17_01.43 25degC_US06_Pan18650PF.mat", "US06"),
        ("06-07-17_08.39 n10degC_US06_Pan18650PF.mat", "US06"),
        ("05-30-17_12.56 0degC_Cycle_1_Pan18650PF.mat", "Cycle_1"),
        ("03-20-17_05.56 25degC_HWFTa_Pan18650PF.mat", "HWFTa"),
        # Contiguous multi-cycle logs keep every cycle name in the label, so
        # the registry can tell them from the split files and drop them.
        (
            "06-23-17_23.35 n20degC_HWFET_UDDS_LA92_NN_Pan18650PF.mat",
            "HWFET_UDDS_LA92_NN",
        ),
        # Not a drive cycle or HPPC log.
        ("06-30-17_16.56 3928_PreChg.mat", None),
    ],
)
def test_cycle_label(name: str, expected: str | None) -> None:
    assert data.cycle_label(name) == expected, (
        f"{name!r} must parse to {expected!r}.  cycle_label is what separates a "
        "split single-cycle log from a contiguous multi-cycle log, and a "
        "contiguous log leaking through would count its data twice."
    )


# SOC counting.  No data needed.  A synthetic frame with a known answer.
def test_add_soc() -> None:
    frame = pl.DataFrame(
        {
            "source_file": ["a", "a", "a", "b", "b"],
            "Ah": [0.0, -1.5, -3.0, 0.0, -0.75],
        }
    )
    soc = data.add_soc(frame, capacity_ah=3.0)["soc"].to_list()
    assert soc == pytest.approx([1.0, 0.5, 0.0, 1.0, 0.75]), (
        f"got {soc}.  With Q = 3 Ah, discharging 1.5 Ah is 50 % SOC and 3 Ah is "
        "empty.  File 'b' must restart at 1.0, because every log starts fully "
        "charged and SOC is counted per source_file."
    )


# File discovery. Checks that expected files are found and that the fit and holdout splits are disjoint.  No data is loaded.
def test_all_five_temperatures_found(raw_root: Path) -> None:
    found = sorted(data.temperature_dirs(raw_root))
    assert found == list(TEMPERATURES), (
        f"expected the five ambient temperatures {list(TEMPERATURES)}, got {found}.  "
        "A missing 25 means the doubled 'Panasonic 18650PF Data' folder was not "
        "flattened into data/raw.  An extra entry means a 'Trise' folder leaked "
        "in; those let the chamber drift and have no single ambient temperature."
    )


def test_one_hppc_log_per_temperature(fit_paths: dict[int, Path]) -> None:
    assert sorted(fit_paths) == list(TEMPERATURES), (
        f"expected one HPPC log at each of {list(TEMPERATURES)}, got "
        f"{sorted(fit_paths)}"
    )
    for temp, path in fit_paths.items():
        assert "hppc" in path.name.lower(), (
            f"the {temp} degC fit log is {path.name!r}, which is not an HPPC file"
        )
        assert "dis5_10p" not in path.name, (
            f"{path.name!r} is a 'dis5_10p' log.  Those hold the discharges "
            "between pulses, not the pulses, and this study does not use them."
        )


def test_every_temperature_has_the_standard_drive_cycles(
    holdout_paths: dict[tuple[int, str], Path],
) -> None:
    for temp in TEMPERATURES:
        cycles = {cycle for (t, cycle) in holdout_paths if t == temp}
        assert {"US06", "UDDS", "LA92", "NN"} <= cycles, (
            f"{temp} degC is missing one of the four standard cycles; found {cycles}"
        )
        assert cycles & {"HWFET", "HWFTa"}, (
            f"{temp} degC has no highway cycle.  It is spelled HWFET at every "
            f"temperature except 25 degC, where it was logged in two parts as "
            f"HWFTa and HWFTb.  Found {cycles}"
        )
        assert {"Cycle_1", "Cycle_2", "Cycle_3", "Cycle_4"} <= cycles, (
            f"{temp} degC is missing one of the four mixed cycles; found {cycles}"
        )


def test_fit_and_holdout_paths_are_disjoint(
    fit_paths: dict[int, Path], holdout_paths: dict[tuple[int, str], Path]
) -> None:
    """The ECM fit must never see a drive-cycle log."""
    overlap = set(fit_paths.values()) & set(holdout_paths.values())
    assert not overlap, (
        f"these logs are in both the fit and the held-out split: {overlap}.  "
        "A leak makes the held-out RMSE meaningless, and it fails quietly by "
        "producing suspiciously good numbers rather than an error."
    )
    assert len(fit_paths) == EXPECTED_FIT_LOGS, (
        f"expected {EXPECTED_FIT_LOGS} HPPC logs, one per temperature, got "
        f"{len(fit_paths)}"
    )
    assert len(holdout_paths) == EXPECTED_HOLDOUT_LOGS, (
        f"expected {EXPECTED_HOLDOUT_LOGS} held-out logs, got {len(holdout_paths)}.  "
        "That is 9 cycles at each of 5 temperatures (US06, HWFET, UDDS, LA92, NN "
        "and the 4 mixed Cycle_N), plus the extra HWFTb highway split unique to "
        "25 degC.  A different count means the raw tree changed, or a contiguous "
        "multi-cycle log got past cycle_label."
    )


def test_mixed_cycles_can_be_excluded(raw_root: Path) -> None:
    split_only = data.drive_cycle_files(raw_root, include_mixed=False)
    leaked = [cycle for (_, cycle) in split_only if cycle.startswith("Cycle_")]
    assert not leaked, f"include_mixed=False still returned {leaked}"
    assert len(split_only) == EXPECTED_SPLIT_ONLY_LOGS, (
        f"expected {EXPECTED_SPLIT_ONLY_LOGS} standard-cycle logs, got "
        f"{len(split_only)}.  That is 5 cycles at each of 5 temperatures, plus "
        "the extra HWFTb split at 25 degC."
    )


# Processed files. These tests load the data and check the processed files. Skipped if the raw data is not present, so CI can run without the 189 MB download.
def test_fit_frame_schema(fit_frame: pl.DataFrame) -> None:
    expected = ["temp_degc", "source_file", *data.MEASUREMENT_COLUMNS, "soc"]
    assert fit_frame.columns == expected, (
        f"fit.parquet columns are {fit_frame.columns}, expected {expected}"
    )
    assert "TimeStamp" not in fit_frame.columns, (
        "TimeStamp is dropped on purpose: it resolves to one second while the "
        "pulses log at 0.1 s, so it cannot order rows.  Its one useful part, "
        "the start of each test, lives in the manifest instead."
    )
    assert "cycle" not in fit_frame.columns, (
        "the fit split is HPPC only, so it has no drive cycle to name"
    )


def test_validation_frame_schema(validation_frame: pl.DataFrame) -> None:
    expected = ["temp_degc", "cycle", "source_file", *data.MEASUREMENT_COLUMNS, "soc"]
    assert validation_frame.columns == expected, (
        f"validation.parquet columns are {validation_frame.columns}, "
        f"expected {expected}"
    )


def test_processed_row_counts(
    fit_frame: pl.DataFrame, validation_frame: pl.DataFrame
) -> None:
    assert fit_frame.height == EXPECTED_FIT_ROWS, (
        f"fit.parquet has {fit_frame.height:,} rows, expected "
        f"{EXPECTED_FIT_ROWS:,}.  This pins the raw tree: a change means logs "
        "were added, removed, or re-downloaded in a different version."
    )
    assert validation_frame.height == EXPECTED_VALIDATION_ROWS, (
        f"validation.parquet has {validation_frame.height:,} rows, expected "
        f"{EXPECTED_VALIDATION_ROWS:,}.  Same pin as above."
    )


def test_both_splits_cover_every_temperature(
    fit_frame: pl.DataFrame, validation_frame: pl.DataFrame
) -> None:
    for name, frame in (("fit", fit_frame), ("validation", validation_frame)):
        found = sorted(frame["temp_degc"].unique())
        assert found == list(TEMPERATURES), (
            f"{name}.parquet covers {found}, expected {list(TEMPERATURES)}"
        )


def test_no_source_file_appears_in_both_splits(
    fit_frame: pl.DataFrame, validation_frame: pl.DataFrame
) -> None:
    """The disjointness guarantee, checked on the data and not just the paths."""
    overlap = set(fit_frame["source_file"].unique()) & set(
        validation_frame["source_file"].unique()
    )
    assert not overlap, (
        f"{overlap} is in both splits.  This is the check that protects the "
        "whole result: if held-out data reaches the fit, the RMSE in step 6 "
        "measures nothing."
    )


def test_manifest_accounts_for_every_row(
    manifest: pl.DataFrame, fit_frame: pl.DataFrame, validation_frame: pl.DataFrame
) -> None:
    """Every row of both processed files traces back to exactly one manifest entry."""
    assert manifest.height == EXPECTED_FIT_LOGS + EXPECTED_HOLDOUT_LOGS, (
        f"the manifest has {manifest.height} rows, expected one per source log"
    )
    for split, frame in (("fit", fit_frame), ("validation", validation_frame)):
        rows = manifest.filter(pl.col("split") == split)
        assert rows["n_rows"].sum() == frame.height, (
            f"the manifest claims {rows['n_rows'].sum():,} rows for the {split} "
            f"split, but {split}.parquet holds {frame.height:,}"
        )
        counted = frame.group_by("source_file").len()
        merged = rows.join(
            counted.with_columns(pl.col("source_file").cast(pl.String)),
            on="source_file",
            how="left",
        )
        mismatched = merged.filter(pl.col("n_rows") != pl.col("len"))
        assert mismatched.is_empty(), (
            f"per-file row counts disagree with the manifest:\n{mismatched}"
        )


def test_time_resets_per_source_file(validation_frame: pl.DataFrame) -> None:
    """Each log has its own time origin, so group before integrating anything.

    This is a guardrail, not a defect check.  Every fit and every validation
    run is scoped to a single log, because each log is its own condition.  The
    test exists so the assumption is written down and fails loudly if some
    later step treats the concatenated Time column as continuous.
    """
    starts = validation_frame.group_by("source_file").agg(pl.col("Time").min())
    worst = starts["Time"].max()
    assert worst == pytest.approx(0.0, abs=1.0), (
        f"one log starts at Time={worst:.1f} s rather than near zero, so the "
        "per-file time origin no longer holds"
    )


def test_manifest_records_the_campaign_order(manifest: pl.DataFrame) -> None:
    """25 degC was tested first and -20 degC last, which matters for aging.

    The cell's 1 C capacity fell from 2.8 Ah to 2.3 Ah over the campaign, so
    the cold results come from a more aged cell than the warm ones.  That is a
    caveat on the final plot, and this keeps it recorded rather than forgotten.
    """
    starts = manifest.filter(pl.col("split") == "fit").sort("start_timestamp")
    order = starts["temp_degc"].to_list()
    assert order == [25, 10, 0, -10, -20], (
        f"HPPC tests ran in the order {order}; the dataset README says the "
        "campaign went 25, 10, 0, -10, -20 degC"
    )
    assert starts["start_timestamp"].null_count() == 0, (
        "a start timestamp failed to parse; the logger format is "
        f"{data._TIMESTAMP_FORMAT!r} applied to strings like '3/11/2017 8:47:03 AM'"
    )


def test_hppc_logs_are_physically_plausible(fit_frame: pl.DataFrame) -> None:
    voltage = fit_frame["Voltage"]
    assert 2.4 < voltage.min() < voltage.max() < 4.3, (
        f"voltage spans {voltage.min():.3f} to {voltage.max():.3f} V.  A healthy "
        "18650PF sits between its 2.5 V cut-off and its 4.2 V full charge, so "
        "anything outside means a mangled column or the wrong file."
    )
    # A 6 C pulse on a 2.9 Ah cell draws about 17 A, and discharge is negative.
    assert fit_frame["Current"].min() < -15.0, (
        f"the largest discharge current is {fit_frame['Current'].min():.1f} A.  "
        "The HPPC protocol pulses up to 6 C, about 17 A, so a smaller peak "
        "means the pulses are missing or the sign convention flipped."
    )


def test_drive_cycles_are_logged_at_ten_hertz(manifest: pl.DataFrame) -> None:
    cycles = manifest.filter(pl.col("split") == "validation")
    worst = cycles["median_dt_s"].max()
    assert worst == pytest.approx(0.1, abs=0.02), (
        f"the slowest drive-cycle log samples at {worst:.3f} s.  The dataset "
        "README promises 0.1 s for drive cycles, and step 5 integrates current "
        "at that rate."
    )


def test_hppc_logs_are_segmented_and_mixed_rate(manifest: pl.DataFrame) -> None:
    """HPPC logs are not one continuous series, and not one sample rate.

    Two facts step 2 has to handle, recorded here so they are not a surprise:

    1. The log skips the discharges between SOC points, so Time jumps.  Each
       log holds roughly 10 to 14 disconnected blocks, and a relaxation fit
       must segment on those gaps instead of running across them.
    2. The rate is about 0.1 s inside a pulse and about 1 s during the rest
       between pulses.  The median reports the rest rate, because rest is most
       of the rows; it is the 0.1 s part that resolves the R0 voltage step.
    """
    hppc = manifest.filter(pl.col("split") == "fit")
    assert (hppc["n_gaps"] > 0).all(), (
        "an HPPC log reports no time gaps, but every one should skip the "
        "discharges between SOC points"
    )
    assert hppc["max_gap_s"].min() > 600, (
        f"the smallest maximum gap is {hppc['max_gap_s'].min():.0f} s; the "
        "skipped discharges take roughly an hour"
    )
    assert (hppc["median_dt_s"] > 0.5).all(), (
        "the HPPC median step should report the ~1 s rest rate"
    )


def test_c20_capacity(raw_root: Path) -> None:
    capacity = data.c20_capacity_ah(raw_root)
    assert capacity == pytest.approx(2.9949, abs=0.001), (
        f"C/20 capacity is {capacity:.4f} Ah, expected 2.9949.  It is the Ah "
        "discharged at 0.145 A from 4.17 V to the 2.5 V cut-off at 25 degC, in "
        "the C20 OCV test run on 8-10 May 2017.  A different value means a "
        "different file matched, or the discharge was cut short."
    )


def test_every_log_starts_fully_charged(
    fit_frame: pl.DataFrame, validation_frame: pl.DataFrame
) -> None:
    """add_soc assumes every log starts at 100 % SOC.  This checks that."""
    for name, frame in (("fit", fit_frame), ("validation", validation_frame)):
        first = frame.group_by("source_file").agg(
            pl.col("Ah").first(), pl.col("Voltage").first()
        )
        assert first["Ah"].abs().max() < 0.001, (
            f"a {name} log starts at Ah = {first['Ah'].abs().max():.4f}.  The "
            "logger resets the Ah counter at the start of every test, and "
            "add_soc counts from that start."
        )
        # 4.0 V, not 4.2 V: three cold drive-cycle logs (-10 and -20 degC)
        # start mid-pulse at -1.7 to -2.8 A, and cold resistance sags a full
        # cell to about 4.05 V.
        assert first["Voltage"].min() > 4.0, (
            f"a {name} log starts at {first['Voltage'].min():.3f} V.  Every test "
            "follows a 1C charge to 4.2 V, so a lower start means a partly "
            "charged cell, and its SOC would be counted from the wrong place."
        )


def test_soc_stays_in_range(
    fit_frame: pl.DataFrame, validation_frame: pl.DataFrame
) -> None:
    for name, frame in (("fit", fit_frame), ("validation", validation_frame)):
        low, high = frame["soc"].min(), frame["soc"].max()
        assert 0.0 <= low and high <= 1.0, (
            f"{name} soc spans {low:.3f} to {high:.3f}.  It should stay inside "
            "0 to 1: the lowest measured point is about 0.07, at the end of the "
            "25 degC HPPC.  Outside that range means the capacity is wrong."
        )


def test_manifest_records_capacity(raw_root: Path, manifest: pl.DataFrame) -> None:
    recorded = manifest["capacity_ah"].unique().to_list()
    assert recorded == [pytest.approx(data.c20_capacity_ah(raw_root))], (
        f"the manifest records capacity {recorded}; it should hold the single "
        "C/20 value that every soc value was counted against"
    )
