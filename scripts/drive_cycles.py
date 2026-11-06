"""Score the LUTs of one or more HPPC test steps on the held-out drive cycles.

Usage: python scripts/drive_cycles.py [TEST_STEP ...]   (default: 5 10 20)

For each drive-cycle log in data/processed/validation.parquet:

* The rows before the last rest row are removed (the cool-down rest at the
  start of the logs cut from the long combined files).  The start SOC comes
  from the rest voltage through the inverse C/20 curve, so the model starts
  at the measured rest voltage.  The rest voltage is the last rest row of
  the log, or, when the log starts under load, the last row of the pause log
  that ends just before it.  A log with neither is not scored (0 degC
  Cycle_1 and Cycle_2: the dataset has no pause log before them).
* The parameters of each row come from the 4 LUTs of the test step
  (data/luts/), read at the row's SOC and measured cell temperature.  Along
  the current, the log values are interpolated between the two pulse
  currents on each side of |I|, with the weight linear in I, and clamped
  outside the pulse currents.  Regen uses the discharge LUTs at |I|.
* V = C/20 OCV(SOC) + I * R0 + the RC voltages, which start at 0.

Writes data/drive/scores_s{TEST_STEP}.parquet, one row per log: the RMS
voltage error over the whole log (from the rest row), and over the rows at or above the lowest
pulse SOC of the test step at that temperature (any C-rate).  Also writes
data/drive/sim_s{TEST_STEP}.parquet with the simulated voltage of each row.
"""

import pickle
import sys
from pathlib import Path

import numpy as np
import polars as pl
from lambda_cv import levels, on_test_step
from param_vs_current import C_RATES, pulse_currents

from battery_sandbox import data, fit_ecm

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "data" / "drive"
#: A row with |Current| above this is a load row (rest rows log 0 A).
LOAD_A = 0.05
#: The pause log before a drive cycle must end at most this long before it.
PAUSE_GAP_S = 10.0


def load_luts(test_step: int) -> list[fit_ecm.Lut]:
    step = "" if test_step == 5 else f"_s{test_step}"
    luts = []
    for c_rate in C_RATES:
        with open(ROOT / "data" / "luts" / f"{c_rate:g}C{step}.pkl", "rb") as f:
            luts.append(pickle.load(f)["lut"])
    return luts


def parameters(
    luts: list[fit_ecm.Lut],
    currents: np.ndarray,
    soc: np.ndarray,
    temp_degc: np.ndarray,
    current: np.ndarray,
) -> dict[str, np.ndarray]:
    """``r0``, ``r`` and ``tau`` of each row, as ``simulate_rc`` takes them."""
    log_p = []
    for lut in luts:
        p = lut.at(soc, temp_degc)
        log_p.append(np.log(np.vstack([p["r0"][None], p["r"], p["tau"]])))
    log_p = np.stack(log_p)  # (current, parameter, row)
    i = np.clip(np.abs(current), currents[0], currents[-1])
    k = np.clip(np.searchsorted(currents, i, side="right") - 1, 0, len(currents) - 2)
    w = (i - currents[k]) / (currents[k + 1] - currents[k])
    rows = np.arange(len(i))
    values = np.exp((1 - w) * log_p[k, :, rows].T + w * log_p[k + 1, :, rows].T)
    n = luts[0].n_rc
    return {"r0": values[0], "r": values[1 : 1 + n], "tau": values[1 + n :]}


def soc_at(curve: pl.DataFrame, v: float) -> float:
    """SOC where the C/20 curve has the voltage ``v`` (above 4.17 V: its slope continues)."""
    grid = np.linspace(0.0, 1.05, 105_001)
    return float(np.interp(v, np.maximum.accumulate(fit_ecm.ocv(curve, grid)), grid))


def pause_rest_voltage(source_file: str, start) -> float | None:
    """Last voltage of the pause log that ends just before a log, or None."""
    path = data.data_root() / source_file
    before = sorted(
        (
            f
            for f in path.parents[1].rglob("*.mat")
            if "drive" not in f.parent.name.lower() and f.name < path.name
        ),
        key=lambda f: f.name,
    )
    if not before:
        return None
    pause = data.load_mat(before[-1])
    gap_s = (start - data._start_timestamp(pause)).total_seconds() - pause["Time"][-1]
    if gap_s > PAUSE_GAP_S or abs(pause["Current"][-1]) > LOAD_A:
        return None
    return float(pause["Voltage"][-1])


def lowest_pulse_soc(test_step: int) -> dict[int, float]:
    """Lowest SOC of the pulses used at each temperature, any C-rate."""
    labeled = fit_ecm.label_pulses(
        data.load_fit(), capacity_ah=data.load_manifest()["capacity_ah"][0]
    )
    used = levels(labeled).filter(on_test_step(test_step))
    return dict(used.group_by("temp_degc").agg(pl.col("soc").min()).iter_rows())


def score_step(
    test_step: int, cycles: pl.DataFrame, currents: np.ndarray, curve: pl.DataFrame
) -> None:
    luts = load_luts(test_step)
    capacity_ah = data.load_manifest()["capacity_ah"][0]
    soc_low = lowest_pulse_soc(test_step)
    scores, sims = [], []
    for (source_file,), log in cycles.group_by("source_file", maintain_order=True):
        t, i, v, ah, temp = (
            log[c].to_numpy()
            for c in ("Time", "Current", "Voltage", "Ah", "Battery_Temp_degC")
        )
        soc = log["soc_start"][0] + (ah - ah[0]) / capacity_ah
        sim = fit_ecm.simulate_rc(
            t, i, fit_ecm.ocv(curve, soc), **parameters(luts, currents, soc, temp, i)
        )
        e = 1000 * (sim - v)
        above = soc >= soc_low[log["temp_degc"][0]]
        scores.append(
            {
                "temp_degc": log["temp_degc"][0],
                "cycle": log["cycle"][0],
                "source_file": source_file,
                "rest_source": log["rest_source"][0],
                "v_rest": log["v_rest"][0],
                "soc_start": float(soc[0]),
                "duration_s": float(t[-1] - t[0]),
                "soc_end": float(soc[-1]),
                "soc_low": soc_low[log["temp_degc"][0]],
                "rms_mv": float(np.sqrt(np.mean(e**2))),
                "rms_above_mv": float(np.sqrt(np.mean(e[above] ** 2))),
                "share_above": float(above.mean()),
                "max_abs_mv": float(np.abs(e).max()),
            }
        )
        sims.append(log.select("source_file", "Time").with_columns(simulated=sim))
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    result = pl.DataFrame(scores).sort("temp_degc", "cycle")
    result.write_parquet(OUT_DIR / f"scores_s{test_step}.parquet")
    pl.concat(sims).write_parquet(OUT_DIR / f"sim_s{test_step}.parquet")
    pl.Config.set_tbl_rows(60)
    print(
        f"test step {test_step} %:",
        result.select(
            "temp_degc", "cycle", "rms_mv", "rms_above_mv", "max_abs_mv"
        ).with_columns(pl.selectors.ends_with("_mv").round(1)),
        flush=True,
    )


def main(test_steps: list[int]) -> None:
    by_rate = pulse_currents()
    currents = np.array([by_rate[c] for c in C_RATES])
    curve = data.c20_ocv_curve()
    manifest = data.load_manifest()
    cycles = (
        data.load_validation()
        .with_columns(
            # Kept: the last rest row and all rows after it.
            (pl.col("Current").abs() > LOAD_A)
            .cum_max()
            .shift(-1, fill_value=True)
            .over("source_file")
            .alias("kept")
        )
        .filter(pl.col("kept"))
        .drop("kept")
    )
    starts = []
    for (source_file,), log in cycles.group_by("source_file", maintain_order=True):
        if abs(log["Current"][0]) <= LOAD_A:
            v_rest, rest_source = log["Voltage"][0], "log"
        else:
            start = manifest.filter(pl.col("source_file") == source_file)
            v_rest = pause_rest_voltage(source_file, start["start_timestamp"][0])
            rest_source = "pause log"
        if v_rest is None:
            print(f"not scored, no rest voltage: {source_file}", flush=True)
            continue
        starts.append(
            {
                "source_file": source_file,
                "rest_source": rest_source,
                "v_rest": v_rest,
                "soc_start": soc_at(curve, v_rest),
            }
        )
    cycles = cycles.with_columns(pl.col("source_file").cast(pl.String)).join(
        pl.DataFrame(starts), on="source_file"
    )
    for test_step in test_steps:
        score_step(test_step, cycles, currents, curve)


if __name__ == "__main__":
    main([int(s) for s in sys.argv[1:]] or [5, 10, 20])
