"""The lambda cross-validation at 1 C.

Usage: python scripts/lambda_cv.py                                             (the grid)
       python scripts/lambda_cv.py LAMBDA_SOC LAMBDA_T FOLD SOC_STEP TEST_STEP  (one fit)

SOC_STEP is the LUT's SOC node step in percent (1 = nodes every 1 %).
TEST_STEP is the HPPC test step in percent: only the 1 C levels on that
step are used (5 = all levels, as tested; 10; 20).

One fit removes the 1 C pulses of fold FOLD from the fit, fits the LUT with
the other pulses, then scores the removed pulses with the fitted LUT.

* SOC folds, FOLD 0 to 3: the inner levels of a test are its used levels between
  the highest and the lowest SOC, numbered i = 1, 2, ... by falling SOC; fold
  f removes those with (i - 1) % 4 == f, in all tests at the same time.
* Temperature folds, FOLD T-10, T0 or T10: remove the whole test at that
  temperature (an inner test, so the LUT interpolates between two tests).

Each removed pulse gets its own leftover voltage (a cell state, not a LUT
value): weighted least squares with the LUT fixed, clipped to the fit's
bounds.

Writes data/cv/soc{LAMBDA_SOC}_t{LAMBDA_T}_f{FOLD}.pkl (with _n{SOC_STEP}
added when the node step is not 1 %, and _s{TEST_STEP} when the test step is
not 5 %), and a .log beside it.  The grid runs each fit in its own process, one at a time: one fit peaks
at about 6 GB, and a process gives all of it back when it ends.  Fits that
already have a result are skipped.  About 2 min per fit.
"""

import pickle
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import polars as pl

from battery_sandbox import data, fit_ecm

C_RATE = 1.0
SOC_FOLDS = ("0", "1", "2", "3")
TEMP_FOLDS = ("T-10", "T0", "T10")
OUT_DIR = Path(__file__).resolve().parents[1] / "data" / "cv"
#: The protocol SOC levels of the 1 C pulses, in test order.  The measured
#: SOC moves away from them (0.079 for 0.05), so a pulse gets its level from
#: its place in the test, not from its SOC.
TEST_LEVELS = (1.0, 0.95, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.25, 0.2, 0.15, 0.1, 0.05)

#: (lambda_SOC, lambda_T, fold, SOC node step in %): lambda_T on the
#: temperature folds at lambda_SOC 3e-2, then lambda_SOC on the SOC folds at
#: the chosen lambda_T (1e-4), then the 2 % and 5 % node steps.  A larger
#: node step makes the same lambda_SOC act about step**3 times more strongly
#: (the bend over a step grows with step**2, squared, over 1/step as many
#: nodes), and lambda_T about step times more weakly (it is summed over the
#: SOC nodes), so lambda_T is scaled by the step.  An earlier, wider
#: lambda_SOC search used the earlier tau bounds; its results are in
#: data/cv/old_tau_bounds/ (see reports/lambda_tuning.md).  Then the 10 %
#: and 20 % test steps at 5 % nodes and the chosen lambda_T.  At 20 % a test
#: has at most 3 inner levels, so fold 3 is empty.
GRID = [
    (*run, 5)
    for run in [
        (3e-2, t, f, 1)
        for t in (1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1)
        for f in TEMP_FOLDS
    ]
    + [(s, 1e-4, f, 1) for s in (1e-2, 3e-2, 1e-1) for f in SOC_FOLDS]
    + [(s, 2e-4, f, 2) for s in (1e-3, 3e-3, 1e-2, 3e-2) for f in SOC_FOLDS]
    + [
        (s, 5e-4, f, 5)
        for s in (1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1)
        for f in SOC_FOLDS
    ]
    + [
        (3e-4, t, f, 5)
        for t in (5e-6, 5e-5, 5e-4, 5e-3, 5e-2, 5e-1, 5e0)
        for f in TEMP_FOLDS
    ]
] + [
    (s, 5e-4, f, 5, test_step)
    for test_step in (10, 20)
    for s in (1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1)
    for f in SOC_FOLDS[: 3 if test_step == 20 else 4]
]


def result_path(
    lambda_soc: float, lambda_t: float, fold: str, soc_step: int, test_step: int
) -> Path:
    step = "" if soc_step == 1 else f"_n{soc_step}"
    step += "" if test_step == 5 else f"_s{test_step}"
    return OUT_DIR / f"soc{lambda_soc:.0e}_t{lambda_t:.0e}_f{fold}{step}.pkl"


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


def on_test_step(test_step: int) -> pl.Expr:
    return (pl.col("level") * 100).round() % test_step == 0


def folds(labeled: pl.DataFrame, test_step: int) -> pl.DataFrame:
    """One row per used pulse at C_RATE, with its SOC ``fold`` (null: always fitted)."""
    return (
        levels(labeled)
        .filter((pl.col("c_rate") == C_RATE) & on_test_step(test_step))
        .sort("temp_degc", "soc", descending=[False, True])
        .with_columns(
            pl.int_range(pl.len()).over("temp_degc").alias("i"),
            pl.len().over("temp_degc").alias("n"),
        )
        .with_columns(
            pl.when((pl.col("i") > 0) & (pl.col("i") < pl.col("n") - 1))
            .then((pl.col("i") - 1) % len(SOC_FOLDS))
            .alias("fold")
        )
    )


def score(
    lut: fit_ecm.Lut,
    curve: pl.DataFrame,
    frame: pl.DataFrame,
    v_slow: float | None = None,
) -> dict[str, float]:
    """Error of one pulse window with the LUT fixed.  ``v_slow`` None: fit it."""
    soc = frame["soc"].to_numpy()
    params = lut.at(soc, frame["Battery_Temp_degC"].to_numpy())
    t, i, v = (frame[c].to_numpy() for c in ("Time", "Current", "Voltage"))
    base = v[0] + fit_ecm.ocv(curve, soc) - fit_ecm.ocv(curve, soc[:1])

    def model(s: float) -> np.ndarray:
        return fit_ecm.simulate_rc(t, i, base - s, **params, v_slow_start=s)

    on = frame["on"].to_numpy()[1:]
    w = np.where(on, 1 / np.sqrt(on.sum()), 1 / np.sqrt((~on).sum()))
    e0 = (model(0.0) - v)[1:]
    if v_slow is None:
        b = (model(1.0) - v)[1:] - e0  # the model is linear in v_slow
        v_slow = -np.sum(w**2 * e0 * b) / np.sum(w**2 * b**2)
        v_slow = float(np.clip(v_slow, fit_ecm._V_SLOW_START_MIN_V, 0.0))
    e = 1000 * (model(v_slow) - v)[1:]
    return {
        "v_slow_start_v": v_slow,
        "mse_pulse": float(np.mean(e[on] ** 2)),
        "mse_rest": float(np.mean(e[~on] ** 2)),
    }


def fit_fold(
    lambda_soc: float, lambda_t: float, fold: str, soc_step: int, test_step: int
) -> None:
    labeled = fit_ecm.label_pulses(
        data.load_fit(), capacity_ah=data.load_manifest()["capacity_ah"][0]
    )
    curve = data.c20_ocv_curve()
    pulses = folds(labeled, test_step)
    if fold in TEMP_FOLDS:
        removed = pulses.filter(pl.col("temp_degc") == int(fold[1:]))
    else:
        removed = pulses.filter(pl.col("fold") == int(fold))
    key = pl.struct("source_file", "pulse_id")
    used = pulses.join(removed, on=["source_file", "pulse_id"], how="anti")
    is_used = key.is_in(used.select("source_file", "pulse_id").to_struct().implode())
    train = labeled.with_columns(
        (pl.col("qualified") & (is_used | (pl.col("c_rate") != C_RATE))).alias(
            "qualified"
        )
    )

    start = time.time()
    soc_nodes = np.linspace(0.0, 1.0, 100 // soc_step + 1)
    lut, diag = fit_ecm.fit_lut(
        train, curve, C_RATE, lambda_soc, lambda_t, soc_nodes=soc_nodes
    )
    fit_s = time.time() - start

    def window(source_file: str, pulse_id: int) -> pl.DataFrame:
        return labeled.filter(
            (pl.col("source_file") == source_file) & (pl.col("pulse_id") == pulse_id)
        )

    held = pl.DataFrame(
        [
            {
                **{k: row[k] for k in ("temp_degc", "soc", "source_file", "pulse_id")},
                **score(lut, curve, window(row["source_file"], row["pulse_id"])),
            }
            for row in removed.iter_rows(named=True)
        ]
    )
    # Check of score(): a fitted pulse with its fitted leftover voltage must
    # give the fit's own RMSE.
    first = diag.pulses.row(0, named=True)
    check = score(
        lut,
        curve,
        window(first["source_file"], first["pulse_id"]),
        first["v_slow_start_v"],
    )
    check_mv = abs(np.sqrt(check["mse_pulse"]) - first["rmse_pulse_mv"])

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with open(result_path(lambda_soc, lambda_t, fold, soc_step, test_step), "wb") as f:
        pickle.dump(
            {
                "lambda_soc": lambda_soc,
                "lambda_t": lambda_t,
                "fold": fold,
                "soc_step": soc_step,
                "test_step": test_step,
                "tau_ranges": fit_ecm.TAU_RANGES_S,
                "lut": lut,
                "fit_pulses": diag.pulses,
                "held": held,
                "status": diag.status,
                "iterations": diag.iterations,
                "fit_s": fit_s,
            },
            f,
        )
    print(
        f"lambda_soc {lambda_soc:g} lambda_t {lambda_t:g} fold {fold} "
        f"nodes {soc_step} %, test step {test_step} %: "
        f"{diag.status}, {diag.iterations} it, {fit_s:.0f} s, {len(held)} removed, "
        f"score check {check_mv:.1e} mV",
        flush=True,
    )


def run_grid() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for run in GRID:
        out = result_path(*run)
        if out.exists():
            continue
        args = [str(x) for x in run]
        with open(out.with_suffix(".log"), "w") as log:
            done = subprocess.run(
                [sys.executable, __file__, *args],
                stdout=log,
                stderr=log,
                check=False,
            )
        last = out.with_suffix(".log").read_text().strip().splitlines()[-1:]
        status = "" if done.returncode == 0 else "FAILED: "
        print(status + (last[0] if last else out.stem), flush=True)


if __name__ == "__main__":
    if len(sys.argv) == 6:
        fit_fold(
            float(sys.argv[1]),
            float(sys.argv[2]),
            sys.argv[3],
            int(sys.argv[4]),
            int(sys.argv[5]),
        )
    else:
        run_grid()
