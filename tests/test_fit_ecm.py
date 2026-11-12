"""Tests for the ECM fit on the HPPC pulses.

Every assert statement carries a message that explains how to fix a fail if observed.
"""

from __future__ import annotations

from pathlib import Path

import casadi as ca
import numpy as np
import polars as pl
import pytest
from scipy.integrate import solve_ivp

from ecm_hppc_granularity import fit_ecm


def _synthetic_log(
    source_file: str, blocks: list[tuple[float, float, float]]
) -> pl.DataFrame:
    """Rows for a list of ``(duration_s, current_a, step_s)`` blocks, back to back.

    A block with ``step_s`` above 5 s puts one logging gap of that length
    before its rows.
    """
    time, current, t = [], [], 0.0
    for duration, amps, step in blocks:
        if step > 5:
            t += step
            step = 1.0
        n = round(duration / step)
        time += [t + k * step for k in range(n + 1)]
        current += [amps] * (n + 1)
        t = time[-1] + step
    return pl.DataFrame({"source_file": source_file, "Time": time, "Current": current})


# Pulse labelling.  No data needed.  A synthetic log with a known answer.
def test_label_pulses() -> None:
    log_a = _synthetic_log(
        "a",
        [
            (20, 0.0, 4),  # rest before pulse 1: only its last row is kept
            (10, -2.9, 1),  # pulse 1, 1 C
            (1200, 0.0, 4),  # full rest: qualified
            (10, -16.85, 1),  # pulse 2, 5.81 C: rounds to 5.8
            (60, 0.0, 4),  # short rest: not qualified
            (20, 0.0, 2000),  # rest after a logging gap: only its last row is kept
            (5, -1.45, 1),  # pulse 3, 0.5 C, cut short: not qualified
            (1200, 0.0, 4),
        ],
    )
    log_b = _synthetic_log("b", [(4, 0.0, 4), (10, -5.8, 1), (1200, 0.0, 4)])
    raw = pl.concat([log_a, log_b])
    # 2.9 Ah is a dummy capacity that makes the C-rates easy to read.  The real
    # fit uses the measured C/20 capacity.
    labeled = fit_ecm.label_pulses(raw, capacity_ah=2.9)

    pulses = labeled.group_by("source_file", "pulse_id", maintain_order=True).agg(
        pl.col("c_rate").first(),
        pl.col("qualified").first(),
        pl.col("Time").first().alias("first_time"),
    )
    assert pulses.drop("first_time").rows() == [
        ("a", 1, 1.0, True),
        ("a", 2, 5.8, False),
        ("a", 3, 0.5, False),
        ("b", 1, 2.0, True),
    ], (
        "Each pulse gets its own pulse_id, counted per source_file, with its "
        "C-rate (median current / capacity) rounded to 0.1 C.  Only a full-length pulse followed by >= 1190 s of "
        "rest before a gap is qualified."
    )

    # The last rest row before each pulse opens its window: 20 s, the end of
    # pulse 1's 1200 s rest (1235 s), the end of the rest after the gap
    # (3334 s), and 4 s in log b.
    assert pulses["first_time"].to_list() == [20.0, 1235.0, 3334.0, 4.0], (
        "A window must start with the single rest row just before its pulse."
    )


def test_every_window_is_rest_row_pulse_rest(labeled_fit: pl.DataFrame) -> None:
    windows = labeled_fit.group_by("source_file", "pulse_id").agg(
        pl.col("on").first().alias("starts_on"),
        pl.col("on").get(1).alias("second_on"),
        pl.col("on").last().alias("ends_on"),
        pl.col("on").cast(pl.Int8).diff().abs().sum().alias("switches"),
    )
    bad = windows.filter(
        pl.col("starts_on")
        | ~pl.col("second_on")
        | pl.col("ends_on")
        | (pl.col("switches") != 2)
    )
    assert bad.is_empty(), (
        f"{bad.height} pulse windows are not one rest row, one pulse block, "
        f"then one rest block:\n{bad}"
    )


# OCV lookup.  No data needed.  A made-up curve with a known answer.
def test_ocv() -> None:
    curve = pl.DataFrame({"soc": [0.0, 0.5, 1.0], "ocv_v": [3.0, 3.6, 4.2]})
    soc = [0.0, 0.5, 1.0, 0.25, 0.75, -0.1, 1.1]
    expected = [3.0, 3.6, 4.2, 3.3, 3.9, 2.88, 4.32]
    assert fit_ecm.ocv(curve, soc) == pytest.approx(expected), (
        "ocv must return the curve values at its points, a straight line "
        "between them, and the end segment's slope beyond them."
    )


# The 3RC tau ranges, in s, fastest first.
_THREE_RC = ((0.2, 6.0), (6.0, 100.0), (100.0, 1200.0))


# Forward model.  No data needed.  Compared with a general ODE solver that
# shares no code with simulate_rc.
def test_simulate_rc() -> None:
    # Rows like an HPPC window: 0.1 s in the pulse, one zero-dt row, 1 s in the
    # rest.  The current changes level inside the pulse, and there is a short
    # charge in the rest.
    time = np.concatenate(
        [np.arange(0.0, 10.0, 0.1), [10.0, 10.0], np.arange(11.0, 301.0)]
    )
    current = np.select(
        [time < 5.0, time < 10.0, (time >= 100.0) & (time < 110.0)],
        [-2.9, -5.8, 1.45],
        0.0,
    )
    # Every parameter changes at every row, as SOC and cell temperature do.
    rng = np.random.default_rng(0)

    def varying(*values: float) -> np.ndarray:
        return np.array(values)[:, None] * np.exp(
            0.3 * rng.normal(size=(len(values), len(time)))
        )

    ocv = 3.7 + 0.01 * rng.normal(size=len(time))
    r0 = varying(0.03)[0]
    r, tau = varying(0.01, 0.015, 0.02), varying(1.0, 30.0, 300.0)
    v_slow_start = -0.004

    # Expected: integrate dv/dt = -v / tau + i * r / tau through each interval
    # with solve_ivp.  A row's current and parameters hold until the next row.
    v = [np.array([0.0, 0.0, v_slow_start])]
    for k in range(len(time) - 1):
        if time[k + 1] == time[k]:
            v.append(v[-1])
            continue
        rates, targets = 1 / tau[:, k], current[k] * r[:, k]
        solution = solve_ivp(
            lambda _, y, rates=rates, targets=targets: rates * (targets - y),
            (time[k], time[k + 1]),
            v[-1],
            rtol=1e-12,
            atol=1e-14,
        )
        v.append(solution.y[:, -1])
    expected = ocv + current * r0 + np.sum(v, axis=1)

    simulated = fit_ecm.simulate_rc(
        time, current, ocv, r0, r, tau, v_slow_start=v_slow_start
    )
    assert simulated == pytest.approx(expected, abs=1e-9), (
        "simulate_rc must match an ODE solver step for step, with the current "
        "and every parameter changing from row to row, and the leftover voltage "
        "on the last branch only.  A difference means a step uses the wrong "
        "row's current, parameters or time step."
    )


def _synthetic_hppc(
    true: fit_ecm.Lut, curve: pl.DataFrame
) -> tuple[pl.DataFrame, list[float]]:
    """Qualified 1 C pulse windows, at 0 and 25 degC, simulated from a known LUT."""
    capacity_ah, amps = 3.0, -3.0
    frames, leftovers = [], []
    for test_degc in (0.0, 25.0):
        for k, soc_pre in enumerate([0.9, 0.7, 0.5, 0.3]):
            v_slow_start = -0.001 * k  # 0 to -3 mV
            time = np.concatenate(
                [[0.0], np.arange(1.0, 11.0, 0.1), np.arange(11.0, 1211.0)]
            )
            on = (time >= 1.0) & (time < 11.0)
            current = np.where(on, amps, 0.0)
            charge = np.concatenate([[0.0], np.cumsum(current[:-1] * np.diff(time))])
            soc = soc_pre + charge / 3600 / capacity_ah
            # The cell warms 0.5 degC in the pulse, then cools back over the rest.
            cell = test_degc + 0.5 * np.clip(time - 1.0, 0, 10) / 10 * np.exp(
                -np.clip(time - 11.0, 0, None) / 300
            )
            ocv = fit_ecm.ocv(curve, soc) + 0.002  # a C/20-like offset
            voltage = fit_ecm.simulate_rc(
                time, current, ocv, **true.at(soc, cell), v_slow_start=v_slow_start
            )
            frames.append(
                pl.DataFrame(
                    {
                        "temp_degc": int(test_degc),
                        "source_file": f"synthetic_{int(test_degc)}",
                        "pulse_id": k + 1,
                        "Time": time,
                        "Current": current,
                        "Voltage": voltage,
                        "Battery_Temp_degC": cell,
                        "soc": soc,
                        "on": on,
                        "c_rate": 1.0,
                        "qualified": True,
                    }
                )
            )
            leftovers.append(v_slow_start)
    return pl.concat(frames), leftovers


# The one-stage fit.  No data needed.  Synthetic pulses from a known 3RC LUT.
def test_fit_lut_recovers_a_known_lut() -> None:
    soc_nodes = np.linspace(0.0, 1.0, 21)
    temp_nodes = np.arange(-5.0, 31.0, 5.0)
    soc = soc_nodes[None, :]
    # Arrhenius in temperature: log values straight in 1/T.
    arrhenius = (1 / (temp_nodes[:, None] + 273.15) - 1 / 298.15) * 3000

    def surface(at_25: float, soc_slope: float, temp_scale: float = 1.0) -> np.ndarray:
        return at_25 * np.exp(soc_slope * soc + temp_scale * arrhenius)

    # Straight in log along SOC and 1/T, so both penalties are 0 at the answer.
    # Each tau stays inside its range at every node.
    true = fit_ecm.Lut(
        1.0,
        temp_nodes,
        soc_nodes,
        r0=surface(0.03, -0.5),
        r=np.array([surface(0.012, -0.3), surface(0.015, -0.4), surface(0.025, -0.6)]),
        tau=np.array(
            [surface(1.0, 0.4, 0.5), surface(20.0, 0.4, 0.5), surface(300.0, 0.5, 0.5)]
        ),
    )
    curve = pl.DataFrame({"soc": [0.0, 0.5, 1.0], "ocv_v": [3.0, 3.6, 4.2]})
    labeled, leftovers = _synthetic_hppc(true, curve)

    lut, diagnostics = fit_ecm.fit_lut(
        labeled,
        curve,
        1.0,
        smoothing_soc=1e-6,
        smoothing_temp=1e-6,
        n_rc=3,
        tau_ranges=_THREE_RC,
        soc_nodes=soc_nodes,
        temp_nodes=temp_nodes,
    )

    at = (diagnostics.pulses["soc"], diagnostics.pulses["cell_temp_degc"])
    fitted, expected = lut.at(*at), true.at(*at)
    for name in ("r0", "r", "tau"):
        assert fitted[name] == pytest.approx(expected[name], rel=0.02), (
            f"{name} at the pulse SOCs and temperatures must match the LUT the "
            "pulses were built from."
        )
    assert diagnostics.pulses["v_slow_start_v"].to_list() == pytest.approx(
        leftovers, abs=2e-4
    ), "The fitted leftover voltage at each pulse start must match the one simulated."


# The CasADi model inside the fit.  No data needed.  Compared with simulate_rc,
# which test_simulate_rc checks against the analytic answer.
def test_casadi_voltage_matches_simulate_rc() -> None:
    soc_nodes = np.linspace(0.0, 1.0, 11)
    temp_nodes = np.arange(-5.0, 31.0, 5.0)
    rng = np.random.default_rng(0)
    # r0, r1, r2, r3, tau1, tau2, tau3
    base = np.log([0.03, 0.01, 0.015, 0.02, 1.0, 30.0, 300.0])[:, None, None]
    log_values = base + 0.3 * rng.normal(size=(7, len(temp_nodes), len(soc_nodes)))
    values = np.exp(log_values)
    lut = fit_ecm.Lut(
        1.0, temp_nodes, soc_nodes, r0=values[0], r=values[1:4], tau=values[4:]
    )

    # One window: pre-pulse row, 10 s pulse at 0.1 s, 300 s rest at 1 s.  SOC
    # and cell temperature cross several nodes, so every row reads different
    # nodes and weights.
    time = np.concatenate([[0.0], np.arange(1.0, 11.0, 0.1), np.arange(11.0, 311.0)])
    on = (time >= 1.0) & (time < 11.0)
    current = np.where(on, -17.4, 0.0)
    soc = (
        0.62
        + np.concatenate([[0.0], np.cumsum(current[:-1] * np.diff(time))]) / 3600 / 3.0
    )
    cell = 12.0 + 0.4 * time / time[-1] * 10
    frame = pl.DataFrame(
        {
            "Time": time,
            "Current": current,
            "Voltage": 3.7,
            "soc": soc,
            "Battery_Temp_degC": cell,
            "on": on,
        }
    )
    curve = pl.DataFrame({"soc": [0.0, 0.5, 1.0], "ocv_v": [3.0, 3.6, 4.2]})
    window = fit_ecm._window(frame, curve, soc_nodes, temp_nodes)
    v_slow_start = -0.003

    nodes = [ca.DM(v.ravel()) for v in log_values]
    expression = fit_ecm._window_voltage(
        window, nodes[0], nodes[1:4], nodes[4:], ca.DM(v_slow_start)
    )
    casadi_v = np.array(ca.evalf(expression))
    ocv = 3.7 - v_slow_start + fit_ecm.ocv(curve, soc) - fit_ecm.ocv(curve, soc[:1])
    numpy_v = fit_ecm.simulate_rc(
        time, current, ocv, **lut.at(soc, cell), v_slow_start=v_slow_start
    )
    assert casadi_v.ravel() == pytest.approx(numpy_v, abs=1e-12), (
        "The CasADi voltage expression must equal simulate_rc with the LUT read "
        "at each row's SOC and cell temperature.  A difference means the node "
        "lookup (interpolation weights or node order) or the model is wrong."
    )


# The drive-cycle score of the final LUTs must not change.  The fixture (from
# scripts/make_udds_fixture.py) holds the 5 % step LUTs of the four C-rates,
# the C/20 curve and the first 10 min of the 25 degC UDDS log, so the test
# needs no raw data and no fit.  It checks the LUT lookup, the interpolation
# along the current and the RC simulation.

UDDS_FIXTURE = Path(__file__).parent / "fixtures" / "udds_25degc_s5.npz"
#: From scripts/make_udds_fixture.py, with the LUTs of commit 4ce0474.
EXPECTED_UDDS_RMS_MV = 5.08702


def test_drive_cycle_score_is_unchanged() -> None:
    f = np.load(UDDS_FIXTURE)
    luts = [
        fit_ecm.Lut(c, f["temp_nodes_degc"], f["soc_nodes"], r0, r, tau)
        for c, r0, r, tau in zip(f["c_rates"], f["r0"], f["r"], f["tau"], strict=True)
    ]
    curve = pl.DataFrame({"soc": f["curve_soc"], "ocv_v": f["curve_ocv_v"]})
    soc, temp, current = f["soc"], f["cell_temp_degc"], f["current"]
    simulated = fit_ecm.simulate_rc(
        f["time"],
        current,
        fit_ecm.ocv(curve, soc),
        **fit_ecm.lut_set_at(luts, f["currents_a"], soc, temp, current),
    )
    rms_mv = 1000 * np.sqrt(np.mean((simulated - f["voltage"]) ** 2))
    assert rms_mv == pytest.approx(EXPECTED_UDDS_RMS_MV, abs=1e-3), (
        f"The 25 degC UDDS score changed: {rms_mv:.4f} mV, expected "
        f"{EXPECTED_UDDS_RMS_MV} mV.  A change in fit_ecm.Lut.at, lut_set_at, ocv "
        "or simulate_rc changed the simulation.  If the change is intended, "
        "rerun scripts/make_udds_fixture.py and update EXPECTED_UDDS_RMS_MV."
    )
