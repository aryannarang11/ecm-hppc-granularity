"""Shared fixtures for all tests. Fixtures are session-scoped because the datafiles are large and slow to load."""

from __future__ import annotations

from pathlib import Path

import polars as pl
import pytest

from ecm_hppc_granularity import data, fit_ecm


@pytest.fixture(scope="session")
def raw_root() -> Path:
    """The raw dataset folder, or skip every test that needs it.

    The skip travels: any test that asks for this fixture, directly or through
    another fixture, skips when the 189 MB download is absent.  That is what
    keeps CI green without the data.
    """
    try:
        return data.data_root()
    except FileNotFoundError as error:
        pytest.skip(str(error))


@pytest.fixture(scope="session")
def fit_paths(raw_root: Path) -> dict[int, Path]:
    """The HPPC logs, keyed by temperature."""
    return data.hppc_files(raw_root)


@pytest.fixture(scope="session")
def holdout_paths(raw_root: Path) -> dict[tuple[int, str], Path]:
    """The drive-cycle logs, keyed by ``(temperature, cycle)``."""
    return data.drive_cycle_files(raw_root)


@pytest.fixture(scope="session")
def processed_dir(raw_root: Path, tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Build the processed parquet files into a throwaway folder.  About 6 s, once."""
    out_dir = tmp_path_factory.mktemp("processed")
    data.build_processed(raw_root, out_dir)
    return out_dir


@pytest.fixture(scope="session")
def fit_frame(processed_dir: Path) -> pl.DataFrame:
    return data.load_fit(processed_dir)


@pytest.fixture(scope="session")
def validation_frame(processed_dir: Path) -> pl.DataFrame:
    return data.load_validation(processed_dir)


@pytest.fixture(scope="session")
def manifest(processed_dir: Path) -> pl.DataFrame:
    return data.load_manifest(processed_dir)


@pytest.fixture(scope="session")
def labeled_fit(fit_frame: pl.DataFrame, manifest: pl.DataFrame) -> pl.DataFrame:
    """The HPPC rows with ``pulse_id``, ``c_rate`` and ``qualified`` added.

    Uses the C/20 capacity the manifest recorded, the same one ``soc`` used.
    """
    return fit_ecm.label_pulses(fit_frame, capacity_ah=manifest["capacity_ah"][0])
