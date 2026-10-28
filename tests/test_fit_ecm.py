"""Tests for the ECM fit on the HPPC pulses.

Every assert statement carries a message that explains how to fix a fail if observed.
"""

from __future__ import annotations

import casadi as ca
import numpy as np
import polars as pl
import pytest
from scipy.integrate import solve_ivp

from battery_sandbox import fit_ecm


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


# Forward model.  No data needed.  Compared with a general ODE solver that
# shares no code with simulate_2rc.
def test_simulate_2rc() -> None:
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

    def varying(value: float) -> np.ndarray:
        return value * np.exp(0.3 * rng.normal(size=len(time)))

    ocv = 3.7 + 0.01 * rng.normal(size=len(time))
    r0, r1, tau1 = varying(0.03), varying(0.01), varying(3.0)
    r2, tau2 = varying(0.02), varying(200.0)
    v2_start = -0.004

    # Expected: integrate dv/dt = -v / tau + i * r / tau through each interval
    # with solve_ivp.  A row's current and parameters hold until the next row.
    v1, v2 = [0.0], [v2_start]
    for k in range(len(time) - 1):
        if time[k + 1] == time[k]:
            v1.append(v1[-1])
            v2.append(v2[-1])
            continue
        rates = np.array([1 / tau1[k], 1 / tau2[k]])
        targets = current[k] * np.array([r1[k], r2[k]])
        solution = solve_ivp(
            lambda _, v, rates=rates, targets=targets: rates * (targets - v),
            (time[k], time[k + 1]),
            [v1[-1], v2[-1]],
            rtol=1e-12,
            atol=1e-14,
        )
        v1.append(solution.y[0, -1])
        v2.append(solution.y[1, -1])
    expected = ocv + current * r0 + np.array(v1) + np.array(v2)

    simulated = fit_ecm.simulate_2rc(
        time, current, ocv, r0, r1, tau1, r2, tau2, v2_start=v2_start
    )
    assert simulated == pytest.approx(expected, abs=1e-9), (
        "simulate_2rc must match an ODE solver step for step, with the current "
        "and every parameter changing from row to row.  A difference means a "
        "step uses the wrong row's current, parameters or time step."
    )


def _synthetic_hppc(
    true: fit_ecm.Lut, curve: pl.DataFrame
) -> tuple[pl.DataFrame, list[float]]:
    """Qualified 1 C pulse windows, at 0 and 25 degC, simulated from a known LUT."""
    capacity_ah, amps = 3.0, -3.0
    frames, leftovers = [], []
    for test_degc in (0.0, 25.0):
        for k, soc_pre in enumerate([0.9, 0.7, 0.5, 0.3]):
            v2_start = -0.001 * k  # 0 to -3 mV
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
            params = true.at(soc, cell)
            ocv = fit_ecm.ocv(curve, soc) + 0.002  # a C/20-like offset
            voltage = fit_ecm.simulate_2rc(
                time, current, ocv, *params.values(), v2_start=v2_start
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
            leftovers.append(v2_start)
    return pl.concat(frames), leftovers


# The one-stage fit.  No data needed.  Synthetic pulses from a known LUT.
def test_fit_lut_recovers_a_known_lut() -> None:
    soc_nodes = np.linspace(0.0, 1.0, 21)
    temp_nodes = np.arange(-5.0, 31.0, 5.0)
    soc = soc_nodes[None, :]
    # Arrhenius in temperature: log values straight in 1/T.
    arrhenius = (1 / (temp_nodes[:, None] + 273.15) - 1 / 298.15) * 3000

    def surface(at_25: float, soc_slope: float) -> np.ndarray:
        return at_25 * np.exp(soc_slope * soc + arrhenius)

    # Straight in log along SOC and 1/T, so both penalties are 0 at the answer.
    true = fit_ecm.Lut(
        1.0,
        temp_nodes,
        soc_nodes,
        r0=surface(0.03, -0.5),
        r1=surface(0.012, -0.3),
        tau1=surface(2.0, 0.4) * np.exp(-0.5 * arrhenius),
        r2=surface(0.025, -0.6),
        tau2=surface(150.0, 0.5) * np.exp(-0.5 * arrhenius),
    )
    curve = pl.DataFrame({"soc": [0.0, 0.5, 1.0], "ocv_v": [3.0, 3.6, 4.2]})
    labeled, leftovers = _synthetic_hppc(true, curve)

    lut, diagnostics = fit_ecm.fit_lut(
        labeled,
        curve,
        1.0,
        smoothing_soc=1e-6,
        smoothing_temp=1e-6,
        soc_nodes=soc_nodes,
        temp_nodes=temp_nodes,
    )

    at = (diagnostics.pulses["soc"], diagnostics.pulses["cell_temp_degc"])
    fitted, expected = lut.at(*at), true.at(*at)
    for name in fit_ecm.PARAMETERS:
        assert fitted[name] == pytest.approx(expected[name], rel=0.02), (
            f"{name} at the pulse SOCs and temperatures must match the LUT the "
            "pulses were built from."
        )
    assert diagnostics.pulses["v2_start_v"].to_list() == pytest.approx(
        leftovers, abs=2e-4
    ), "The fitted leftover v2 at each pulse start must match the one simulated."


# The CasADi model inside the fit.  No data needed.  Compared with simulate_2rc,
# which test_simulate_2rc checks against the analytic answer.
def test_casadi_voltage_matches_simulate_2rc() -> None:
    soc_nodes = np.linspace(0.0, 1.0, 11)
    temp_nodes = np.arange(-5.0, 31.0, 5.0)
    rng = np.random.default_rng(0)
    base = np.log([0.03, 0.01, 2.0, 0.02, 300.0])[:, None, None]
    log_values = base + 0.3 * rng.normal(size=(5, len(temp_nodes), len(soc_nodes)))
    lut = fit_ecm.Lut(1.0, temp_nodes, soc_nodes, *np.exp(log_values))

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
    v2_start = -0.003

    nodes = [ca.DM(values.ravel()) for values in log_values]
    casadi_v = np.array(
        ca.evalf(fit_ecm._window_voltage(window, nodes, ca.DM(v2_start)))
    )
    ocv = 3.7 - v2_start + fit_ecm.ocv(curve, soc) - fit_ecm.ocv(curve, soc[:1])
    numpy_v = fit_ecm.simulate_2rc(
        time, current, ocv, *lut.at(soc, cell).values(), v2_start=v2_start
    )
    assert casadi_v.ravel() == pytest.approx(numpy_v, abs=1e-12), (
        "The CasADi voltage expression must equal simulate_2rc with the LUT read "
        "at each row's SOC and cell temperature.  A difference means the node "
        "lookup (interpolation weights or node order) or the model is wrong."
    )
