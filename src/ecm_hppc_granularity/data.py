"""Locate and load the Kollmeyer Panasonic 18650PF test logs.


The dataset includes .mat files. The goal is to create processed files that can
be used to fit and validate an R02RC ECM. This module locates the datafiles,
loads the important files into dataframes, adds an SOC column, and writes them
into appended parquet files.
Two processed files are created:
1. fit.parquet: contains the HPPC pulse files (pulses and rests, no step-downs),
   which are used to fit the ECM
2. validation.parquet: contains the drive-cycle files, which are held out for validation.

To create these processed files, run the following command:
    uv run python -m ecm_hppc_granularity.data

See ``data/README.md`` for the expected layout of the dataset.
"""

from __future__ import annotations

import re
from datetime import datetime
from pathlib import Path

import polars as pl
from scipy.io import loadmat

_RAW_DIRNAME = "raw"
_PROCESSED_DIRNAME = "processed"

#: File names written by :func:`build_processed`, inside ``data/processed``.
FIT_FILE = "fit.parquet"
VALIDATION_FILE = "validation.parquet"
MANIFEST_FILE = "manifest.parquet"

#: Measured columns carried into the processed files, which then gain a
#: derived ``soc`` column.  ``TimeStamp`` is dropped: it resolves
#: to one second, the logs sample at 0.1 s, and ``Time`` already orders rows
#: within a log.  The one useful part of it, the start of each test, survives
#: per file in the manifest.  ``Chamber_Temp_degC`` is dropped too: the logger
#: recorded it only at 25 degC and in some -10 degC logs, and it is NaN
#: everywhere else.  ``temp_degc`` gives the chamber setpoint for every row.
MEASUREMENT_COLUMNS = (
    "Time",
    "Voltage",
    "Current",
    "Ah",
    "Wh",
    "Power",
    "Battery_Temp_degC",
)

#: The Digatron logger writes a non-padded 12-hour stamp, "3/11/2017 8:47:03 AM".
_TIMESTAMP_FORMAT = "%m/%d/%Y %I:%M:%S %p"

#: A step in ``Time`` longer than this means the log skipped a test section.
#: The logged rates are 0.1 s and 1 s, so 5 s is well clear of both.
_GAP_THRESHOLD_S = 5.0

#: Fields of the ``meas`` struct, in file order.  See the dataset README.
COLUMNS = (
    "TimeStamp",
    "Voltage",
    "Current",
    "Ah",
    "Wh",
    "Power",
    "Battery_Temp_degC",
    "Time",
    "Chamber_Temp_degC",
)

#: Standard drive cycles, as they appear in the split (single-cycle) files.
#: At 25 degC the highway cycle was logged in two parts, "HWFTa" and "HWFTb".
DRIVE_CYCLES = ("US06", "HWFET", "HWFTa", "HWFTb", "UDDS", "LA92", "NN")

#: The four mixed cycles.  Each is a random sequence of the standard cycles,
#: logged as its own test, so it does not duplicate the split files.
MIXED_CYCLES = ("Cycle_1", "Cycle_2", "Cycle_3", "Cycle_4")

_TEMP_DIR_RE = re.compile(r"^(-?\d+)degC$")
_DESCRIPTOR_RE = re.compile(r"^n?-?\d+degC_(?P<label>.+?)_Pan18650PF$")


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def data_root() -> Path:
    """Return the folder holding the raw ``.mat`` logs, ``data/raw``.

    Raises:
        FileNotFoundError: if the folder is absent.
    """
    root = _repo_root() / "data" / _RAW_DIRNAME
    if not root.is_dir():
        raise FileNotFoundError(
            f"raw dataset not found at {root}; download it from "
            f"https://data.mendeley.com/datasets/wykht8y7tg/1 and unpack it "
            f"there.  See data/README.md for the layout."
        )
    return root


def processed_root() -> Path:
    """Return the folder holding the processed parquet files.

    Unlike :func:`data_root`, this does not require the folder to exist;
    :func:`build_processed` creates it.
    """
    return data_root().parent / _PROCESSED_DIRNAME


def cycle_label(path: Path | str) -> str | None:
    """Return the test label of a log file, or ``None`` if the name does not match.

    A file name is a timestamp, a space, then a descriptor::

        03-20-17_01.43 25degC_US06_Pan18650PF.mat  ->  "US06"
        06-23-17_23.35 n20degC_HWFET_UDDS_LA92_NN_Pan18650PF.mat
            ->  "HWFET_UDDS_LA92_NN"

    A label with more than one cycle in it is a contiguous multi-cycle log.
    Those logs repeat data that the split files already hold, so the
    registries drop them.
    """
    stem = Path(path).stem
    _, _, descriptor = stem.partition(" ")
    match = _DESCRIPTOR_RE.match(descriptor or stem)
    return match.group("label") if match else None


def temperature_dirs(root: Path | None = None) -> dict[int, Path]:
    """Map each ambient test temperature in degC to its folder.

    The "Trise" folders are left out.  Those tests let the chamber drift, so
    they have no single ambient temperature.
    """
    root = root if root is not None else data_root()
    found: dict[int, Path] = {}
    for path in sorted(root.rglob("*degC")):
        if not path.is_dir() or "Trise" in str(path.relative_to(root)):
            continue
        match = _TEMP_DIR_RE.match(path.name)
        if match is None:
            continue
        temp = int(match.group(1))
        if temp in found:
            raise RuntimeError(f"two folders for {temp} degC: {found[temp]} and {path}")
        found[temp] = path
    if not found:
        raise RuntimeError(f"no temperature folders under {root}")
    return found


def hppc_files(root: Path | None = None) -> dict[int, Path]:
    """Map each temperature to its five-pulse HPPC log.

    These are the only files the ECM fit may read.  The companion
    "dis5_10p" logs hold the discharges between the pulses and are not
    included.
    """
    files: dict[int, Path] = {}
    for temp, folder in temperature_dirs(root).items():
        hits = sorted(p for p in folder.rglob("*.mat") if "hppc" in p.name.lower())
        if len(hits) != 1:
            raise RuntimeError(
                f"expected one HPPC log at {temp} degC, found {len(hits)}: {hits}"
            )
        files[temp] = hits[0]
    return files


def step_down_logs(root: Path | None = None) -> dict[int, pl.DataFrame]:
    """Map each temperature to the "dis5_10p" log beside its HPPC log.

    That log holds the step-down discharges between the HPPC pulse sets, at
    0.87 A, and the rest after each (rows every 60 s, then every 300 s).  Its
    ``Time`` is moved onto the HPPC log's ``Time``, by the start stamps (to
    1 s).  The two logs share one Ah counter.
    """
    logs = {}
    for temp, hppc in hppc_files(root).items():
        hits = sorted(hppc.parent.glob("*dis5_10p.mat"))
        if len(hits) != 1:
            raise RuntimeError(
                f"expected one step-down log at {temp} degC, found {len(hits)}: {hits}"
            )
        log = load_mat(hits[0])
        start = _start_timestamp(log) - _start_timestamp(load_mat(hppc))
        offset_s = start.total_seconds()
        logs[temp] = log.select(
            pl.col("Time") + offset_s, *(pl.col(c) for c in MEASUREMENT_COLUMNS[1:])
        )
    return logs


def drive_cycle_files(
    root: Path | None = None, *, include_mixed: bool = True
) -> dict[tuple[int, str], Path]:
    """Map ``(temperature_degC, cycle)`` to its held-out drive-cycle log.

    Args:
        root: dataset folder; defaults to :func:`data_root`.
        include_mixed: also return the four mixed ``Cycle_N`` logs.

    Every file here is held out.  The ECM fit never reads them.
    """
    wanted = set(DRIVE_CYCLES) | (set(MIXED_CYCLES) if include_mixed else set())
    files: dict[tuple[int, str], Path] = {}
    for temp, folder in temperature_dirs(root).items():
        for path in sorted(folder.rglob("*.mat")):
            if "drive" not in path.parent.name.lower():
                continue
            label = cycle_label(path)
            if label not in wanted:
                continue
            key = (temp, label)
            if key in files:
                raise RuntimeError(f"two logs for {key}: {files[key]} and {path}")
            files[key] = path
    if not files:
        raise RuntimeError(f"no drive-cycle logs under {root}")
    return files


def load_mat(path: Path | str) -> pl.DataFrame:
    """Read one Digatron log into a dataframe with the columns of :data:`COLUMNS`.

    ``Time`` is seconds from the start of the file.  ``TimeStamp`` is left as
    the raw wall-clock string; the tests log at 0.1 s, which the one-second
    stamp cannot resolve.
    """
    meas = loadmat(path)["meas"][0, 0]
    frame: dict[str, object] = {}
    for name in COLUMNS:
        column = meas[name].ravel()
        if name == "TimeStamp":
            frame[name] = [str(cell.item()) if cell.size else None for cell in column]
        else:
            frame[name] = column.astype(float)
    return pl.DataFrame(frame)


def _start_timestamp(frame: pl.DataFrame) -> datetime | None:
    """Parse the first wall-clock stamp of a log, or ``None`` if it is unusable.

    Only the first row is parsed, so this costs one call per file and not one
    per sample.
    """
    if frame.height == 0:
        return None
    raw = frame["TimeStamp"][0]
    if raw is None:
        return None
    try:
        # Naive on purpose.  The data doesn't include timezone info.
        # We assume all testing was done in the same timezone, so the relative times are correct.
        # We also only use this data for sorting by time, so the absolute timezone doesn't matter.
        # Ruff checks for timezone-naive datetimes, adding noqa: DTZ007 to silence the warning.
        return datetime.strptime(raw, _TIMESTAMP_FORMAT)  # noqa: DTZ007
    except ValueError:
        return None


def c20_discharge(root: Path | None = None) -> pl.DataFrame:
    """Return the discharge rows of the C/20 test at 25 degC.

    Raises:
        FileNotFoundError: if there is not exactly one C/20 log at 25 degC.
        RuntimeError: if the discharge stops short of the voltage cut-off.
    """
    folder = temperature_dirs(root)[25]
    # Match on the file name only; the containing folder's name also has "C20".
    hits = sorted(p for p in folder.rglob("*.mat") if "C20" in p.name)
    if len(hits) != 1:
        raise FileNotFoundError(
            f"expected one C/20 log under {folder}, found {len(hits)}: {hits}"
        )
    discharge = load_mat(hits[0]).filter(pl.col("Current") < -0.01)
    if discharge["Voltage"][-1] > 2.55:
        raise RuntimeError(
            f"the C/20 discharge in {hits[0].name} ends at "
            f"{discharge['Voltage'][-1]:.3f} V, short of the 2.5 V cut-off, "
            "so it did not measure the full capacity"
        )
    return discharge


def c20_capacity_ah(root: Path | None = None) -> float:
    """Return the cell capacity in Ah, from the C/20 discharge at 25 degC.

    A C/20 discharge is slow enough that almost no capacity is lost to
    resistance, so it is the closest the dataset gets to the true capacity.
    It measures 2.9949 Ah, from 4.17 V to the 2.5 V cut-off.

    Timing caveat: the dataset README places a C/20 test right after break-in,
    but the file in this download ran on 8-10 May 2017.  That is after all the
    25 and 10 degC testing, and before 0, -10 and -20 degC.  The cell aged over
    the campaign, so this one value slightly understates the capacity for the
    March tests and slightly overstates it for the June tests.
    """
    discharge = c20_discharge(root)
    # A difference, not -Ah.min(): the log starts at +0.027 Ah after a top-up.
    return float(discharge["Ah"][0] - discharge["Ah"][-1])


def c20_ocv_curve(root: Path | None = None) -> pl.DataFrame:
    """Return the C/20 discharge as a pseudo-OCV curve: ``soc`` and ``ocv_v``.

    ``soc`` runs from 0 (the 2.5 V cut-off) up to 1 (the start of the
    discharge), counted against the same capacity as :func:`c20_capacity_ah`.
    The voltage is measured under the small C/20 load, so it reads a few mV
    below true OCV.  The ECM fit uses only OCV changes over one pulse, where
    that offset cancels.  The curve is measured at 25 degC only, and is used
    at every temperature.
    """
    discharge = c20_discharge(root)
    capacity_ah = discharge["Ah"][0] - discharge["Ah"][-1]
    return discharge.select(
        (1 + (pl.col("Ah") - pl.col("Ah").first()) / capacity_ah).alias("soc"),
        pl.col("Voltage").alias("ocv_v"),
    ).sort("soc")


def add_soc(frame: pl.DataFrame, capacity_ah: float) -> pl.DataFrame:
    """Append a coulomb-counted ``soc`` column, from 1.0 (full) down.

    Counted separately per ``source_file``, so it works on one log or on a
    whole concatenated split.  It relies on every log starting fully charged,
    which is the dataset protocol: each test follows a 1C charge to 4.2 V.
    """
    start = pl.col("Ah").first().over("source_file")
    return frame.with_columns((1 + (pl.col("Ah") - start) / capacity_ah).alias("soc"))


def _prepare(
    path: Path, root: Path, temp_degc: int, cycle: str | None, capacity_ah: float
) -> tuple[pl.DataFrame, dict[str, object]]:
    """Load one log, tag it, add SOC, and describe it for the manifest."""
    raw = load_mat(path)
    source_file = str(path.relative_to(root))

    tagged = raw.select(
        pl.lit(temp_degc, dtype=pl.Int16).alias("temp_degc"),
        pl.lit(cycle, dtype=pl.String).cast(pl.Categorical).alias("cycle"),
        pl.lit(source_file, dtype=pl.String).cast(pl.Categorical).alias("source_file"),
        *(pl.col(name).cast(pl.Float64) for name in MEASUREMENT_COLUMNS),
    )
    if cycle is None:
        tagged = tagged.drop("cycle")
    tagged = add_soc(tagged, capacity_ah)

    time = raw["Time"]
    steps = time.diff().drop_nulls()
    entry: dict[str, object] = {
        "source_file": source_file,
        "temp_degc": temp_degc,
        "cycle": cycle,
        "start_timestamp": _start_timestamp(raw),
        "n_rows": raw.height,
        "duration_s": float(time[-1] - time[0]) if raw.height else 0.0,
        # The HPPC logs mix two rates: about 0.1 s through a pulse and about
        # 1 s through the rest between pulses.  The median reports the rest
        # rate, because rest dominates the row count, so it understates the
        # resolution available for the R0 step.  min_dt_s is the honest number
        # for that.
        "median_dt_s": float(steps.median() or 0.0),
        "min_dt_s": float(steps.min() or 0.0),
        # An HPPC log skips the discharges between SOC points, so its Time
        # column jumps.  n_gaps + 1 is the number of contiguous blocks, and
        # step 2 must segment on these before fitting any relaxation.
        "n_gaps": int((steps > _GAP_THRESHOLD_S).sum()),
        "max_gap_s": float(steps.max() or 0.0),
        "capacity_ah": capacity_ah,
    }
    return tagged, entry


def build_processed(
    root: Path | None = None,
    out_dir: Path | None = None,
    *,
    include_mixed: bool = True,
) -> dict[str, Path]:
    """Concatenate each split into one parquet file and write three files.

    ``fit.parquet`` holds the HPPC pulse logs (pulses and rests, no
    step-downs).  The fit also reads the step-down logs and the C/20 curve
    from the raw files, but never the drive cycles.  ``validation.parquet``
    holds every drive-cycle log, held out.  ``manifest.parquet`` has one row
    per source log.  Both data files gain a ``soc`` column, counted against
    :func:`c20_capacity_ah`.

    ``Time`` restarts at zero in every log, so group by ``source_file`` before
    integrating anything.  Each fit and each validation run is scoped to a
    single log, because each log is its own test condition.

    Args:
        root: raw data folder; defaults to :func:`data_root`.
        out_dir: output folder; defaults to :func:`processed_root`.
        include_mixed: also hold out the four mixed ``Cycle_N`` logs.

    Returns:
        A mapping of ``"fit"``, ``"validation"`` and ``"manifest"`` to the
        files written.

    Raises:
        RuntimeError: if a file appears in both splits.
    """
    root = root if root is not None else data_root()
    out_dir = out_dir if out_dir is not None else processed_root()

    fit_paths = hppc_files(root)
    holdout_paths = drive_cycle_files(root, include_mixed=include_mixed)

    # Guard here and not only in the tests.  A test can be skipped when the
    # data is absent; this cannot.  A leak would silently make the held-out
    # RMSE meaningless rather than raise.
    overlap = set(fit_paths.values()) & set(holdout_paths.values())
    if overlap:
        raise RuntimeError(
            f"a log is in both the fit and the held-out split: {overlap}"
        )

    capacity_ah = c20_capacity_ah(root)

    fit_frames, holdout_frames, manifest_rows = [], [], []
    for temp, path in sorted(fit_paths.items()):
        frame, entry = _prepare(path, root, temp, None, capacity_ah)
        fit_frames.append(frame)
        manifest_rows.append({**entry, "split": "fit"})
    for (temp, cycle), path in sorted(holdout_paths.items()):
        frame, entry = _prepare(path, root, temp, cycle, capacity_ah)
        holdout_frames.append(frame)
        manifest_rows.append({**entry, "split": "validation"})

    out_dir.mkdir(parents=True, exist_ok=True)
    written = {
        "fit": out_dir / FIT_FILE,
        "validation": out_dir / VALIDATION_FILE,
        "manifest": out_dir / MANIFEST_FILE,
    }
    pl.concat(fit_frames, how="vertical").write_parquet(written["fit"])
    pl.concat(holdout_frames, how="vertical").write_parquet(written["validation"])
    manifest = pl.DataFrame(manifest_rows).select(
        pl.col("split").cast(pl.Categorical),
        pl.col("source_file"),
        # Match the dtypes the two processed files use, so a join needs no casting.
        pl.col("temp_degc").cast(pl.Int16),
        pl.col("cycle").cast(pl.Categorical),
        pl.col("start_timestamp"),
        pl.col("n_rows").cast(pl.Int64),
        pl.col("duration_s"),
        pl.col("median_dt_s"),
        pl.col("min_dt_s"),
        pl.col("n_gaps").cast(pl.Int32),
        pl.col("max_gap_s"),
        # The capacity every soc value was counted against.
        pl.col("capacity_ah"),
    )
    manifest.write_parquet(written["manifest"])
    return written


def _read(name: str, out_dir: Path | None) -> pl.DataFrame:
    path = (out_dir if out_dir is not None else processed_root()) / name
    if not path.is_file():
        raise FileNotFoundError(
            f"{path} not found; build it with 'uv run python -m ecm_hppc_granularity.data'"
        )
    return pl.read_parquet(path)


def load_fit(out_dir: Path | None = None) -> pl.DataFrame:
    """Load the HPPC pulse data.  This is the only split the ECM fit may read."""
    return _read(FIT_FILE, out_dir)


def load_validation(out_dir: Path | None = None) -> pl.DataFrame:
    """Load the held-out drive-cycle data."""
    return _read(VALIDATION_FILE, out_dir)


def load_manifest(out_dir: Path | None = None) -> pl.DataFrame:
    """Load the per-log manifest: split, temperature, cycle, start time, size."""
    return _read(MANIFEST_FILE, out_dir)


if __name__ == "__main__":
    written = build_processed()
    print(f"wrote {', '.join(str(path) for path in written.values())}")
