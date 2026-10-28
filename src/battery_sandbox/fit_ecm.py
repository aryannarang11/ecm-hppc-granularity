"""Fit an R0 + 2RC equivalent-circuit model to the HPPC pulses in fit.parquet."""

from __future__ import annotations

from dataclasses import dataclass

import casadi as ca
import numpy as np
import polars as pl
from scipy.sparse import coo_matrix

#: SOC nodes of a fitted LUT: 0 to 1 in 1 % steps.
SOC_NODES = np.linspace(0.0, 1.0, 101)

#: Temperature nodes of a fitted LUT, in degC: every 1 degC over the measured
#: HPPC cell temperatures (-20.4 to 27.9 degC), rounded outward.
TEMP_NODES_DEGC = np.arange(-21.0, 29.0)

#: The fitted parameters, in the order the fit stores them.
PARAMETERS = ("r0", "r1", "tau1", "r2", "tau2")

#: Time-constant bounds, in s.  tau1 >= 0.2 s because pulse rows are 0.1 s
#: apart.  tau1 <= 6 s and tau2 >= 18 s keep the fast and slow branches apart.
#: tau2 <= 1200 s, the length of the rest: beyond it the data cannot separate
#: R2 from tau2.
_TAU1_RANGE_S = (0.2, 6.0)
_TAU2_RANGE_S = (18.0, 1200.0)

#: Lower bound on the leftover v2 at a pulse start, in V (the upper bound is 0).
#: The largest measured leftover is ~13.5 mV (-20 degC).  Without both this and
#: the tau2 cap, a huge negative v2 with a huge tau2 acts as a linear voltage
#: drift through the rest, which the fit then uses.
_V2_START_MIN_V = -0.05

#: Start values for the RC branches.  R0 starts from the voltage step at each
#: pulse start.
_START = {"r1": 0.01, "tau1": 2.0, "r2": 0.02, "tau2": 300.0}

_KELVIN = 273.15

#: A row with |Current| above this is a pulse row.  Rest rows log exactly 0 A.
_ON_THRESHOLD_A = 0.05

#: A step longer than this between two rows is a logging gap.  In the HPPC
#: logs each gap hides a step-down discharge, which is logged in another file.
_GAP_THRESHOLD_S = 5.0

#: The pulses last 10 s (logged as 9.9 s).  A shorter one hit the voltage limit.
_MIN_PULSE_S = 9.5

#: A pulse is fitted only if the full 20 min rest follows it (logged as about
#: 1200 s).  The rest before a step-down discharge logs as only 59 s.
_MIN_REST_S = 1190.0


def label_pulses(frame: pl.DataFrame, capacity_ah: float) -> pl.DataFrame:
    """Split the HPPC rows into pulse windows, one per ``pulse_id``.

    ``pulse_id`` counts the pulses in each ``source_file`` from 1.  One window
    holds, in time order:

    1. the last rest row before the pulse, taken as the rested (OCV) state;
    2. the pulse rows;
    3. the rest rows after the pulse, up to the next pulse or the first
       logging gap.

    Two back-to-back windows share one row: the last row of window k is also
    the first row of window k + 1, so that row appears twice.  Rows in no
    window (the rest of a pre-pulse rest, and the rows after a gap) are
    dropped.

    Added columns: ``on`` (a pulse row), ``pulse_id``, ``c_rate`` (the median
    pulse current divided by ``capacity_ah``, the measured C/20 capacity,
    rounded to 0.1 C) and ``qualified`` (a full-length pulse followed by
    the full 20 min rest, so the fit may use it).
    """
    per_file = "source_file"
    on = pl.col("Current").abs() > _ON_THRESHOLD_A
    starts = on & ~on.shift(1, fill_value=False).over(per_file)
    gap = (pl.col("Time").diff().over(per_file) > _GAP_THRESHOLD_S).fill_null(False)

    labeled = frame.with_row_index("_row").with_columns(
        on.alias("on"),
        starts.cum_sum().over(per_file).alias("pulse_id"),
        (gap & ~starts).alias("_gap"),
    )
    window = [per_file, "pulse_id"]
    after_gap = pl.col("_gap").cum_sum().over(window) > 0
    labeled = labeled.with_columns(
        pl.when((pl.col("pulse_id") > 0) & ~after_gap)
        .then(pl.col("pulse_id"))
        .alias("pulse_id")
    )

    # The row just before each pulse, relabelled as the start of that window.
    before_start = ~pl.col("on") & pl.col("on").shift(-1).over(per_file)
    next_id = pl.col("pulse_id").shift(-1).over(per_file)
    pre_pulse = labeled.with_columns(next_id.alias("pulse_id")).filter(before_start)
    labeled = (
        pl.concat([labeled.filter(pl.col("pulse_id").is_not_null()), pre_pulse])
        .sort("_row", "pulse_id")
        .drop("_row", "_gap")
    )

    pulse_current = pl.col("Current").filter(pl.col("on")).median().over(window)
    c_rate = (-pulse_current / capacity_ah).round(1)

    pulse_time = pl.col("Time").filter(pl.col("on"))
    pulse_s = (pulse_time.max() - pulse_time.min()).over(window)
    rest_s = (pl.col("Time").max() - pulse_time.max()).over(window)

    return labeled.with_columns(
        c_rate.alias("c_rate"),
        ((pulse_s >= _MIN_PULSE_S) & (rest_s >= _MIN_REST_S)).alias("qualified"),
    )


def ocv(curve: pl.DataFrame, soc: np.ndarray) -> np.ndarray:
    """Piecewise-linear OCV at ``soc``, from a curve with ``soc`` and ``ocv_v``.

    Use with ``data.c20_ocv_curve``.  Outside the curve, the slope of the end
    segment continues.
    """
    x, y = curve["soc"].to_numpy(), curve["ocv_v"].to_numpy()
    soc = np.atleast_1d(np.asarray(soc, dtype=float))
    v = np.interp(soc, x, y)
    below, above = soc < x[0], soc > x[-1]
    v[below] = y[0] + (soc[below] - x[0]) * (y[1] - y[0]) / (x[1] - x[0])
    v[above] = y[-1] + (soc[above] - x[-1]) * (y[-1] - y[-2]) / (x[-1] - x[-2])
    return v


def simulate_2rc(
    time: np.ndarray,
    current: np.ndarray,
    ocv: np.ndarray,
    r0: np.ndarray,
    r1: np.ndarray,
    tau1: np.ndarray,
    r2: np.ndarray,
    tau2: np.ndarray,
    v2_start: float = 0.0,
) -> np.ndarray:
    """Terminal voltage of an R0 + 2RC model, one value per row.

    ``v = ocv + current * r0 + v1 + v2``, with discharge current negative.
    Each RC branch follows ``dv/dt = -v / tau + current / C``, where
    ``C = tau / r``.  The current of a row is held until the next row, so each
    step uses the exact solution for a constant current:
    ``v[n+1] = v[n] * exp(-dt / tau) + r * (1 - exp(-dt / tau)) * current[n]``.
    That handles the mixed 0.1 s / 1 s sampling and the zero-dt rows.

    The parameters are per-row arrays or single values.  ``v1`` starts at 0
    and ``v2`` at ``v2_start``: the slow-branch voltage left over from what
    came before.
    """
    time = np.asarray(time, dtype=float)
    n = len(time)
    current, ocv, r0, r1, tau1, r2, tau2 = (
        np.broadcast_to(np.asarray(x, dtype=float), (n,))
        for x in (current, ocv, r0, r1, tau1, r2, tau2)
    )
    dt = np.diff(time)
    decay1 = np.exp(-dt / tau1[:-1])
    decay2 = np.exp(-dt / tau2[:-1])
    step1 = r1[:-1] * (1 - decay1) * current[:-1]
    step2 = r2[:-1] * (1 - decay2) * current[:-1]

    v1 = np.zeros(n)
    v2 = np.zeros(n)
    v2[0] = v2_start
    for k in range(n - 1):
        v1[k + 1] = v1[k] * decay1[k] + step1[k]
        v2[k + 1] = v2[k] * decay2[k] + step2[k]
    return ocv + current * r0 + v1 + v2


def _axis_position(
    nodes: np.ndarray, values: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Lower node index and fraction for linear interpolation along ``nodes``.

    Beyond the end nodes the fraction goes outside 0 to 1, which continues the
    trend of the end segment.
    """
    index = np.clip(np.searchsorted(nodes, values, side="right") - 1, 0, len(nodes) - 2)
    return index, (values - nodes[index]) / (nodes[index + 1] - nodes[index])


def _temp_axis(temp_degc: np.ndarray) -> np.ndarray:
    """-1/T in 1/K: rises with temperature, and straight lines in it are Arrhenius."""
    return -1.0 / (np.asarray(temp_degc, dtype=float) + _KELVIN)


def _interpolate(
    log_nodes: np.ndarray,
    s_index: np.ndarray,
    s_frac: np.ndarray,
    t_index: np.ndarray,
    t_frac: np.ndarray,
) -> np.ndarray:
    """Log parameters at given positions, from nodes of shape (parameter, T, SOC)."""
    low = (1 - s_frac) * log_nodes[:, t_index, s_index] + s_frac * log_nodes[
        :, t_index, s_index + 1
    ]
    high = (1 - s_frac) * log_nodes[:, t_index + 1, s_index] + s_frac * log_nodes[
        :, t_index + 1, s_index + 1
    ]
    return (1 - t_frac) * low + t_frac * high


@dataclass(frozen=True)
class Lut:
    """R0 + 2RC parameters on a grid of SOC x cell temperature, for one C-rate.

    Each parameter array has shape ``(len(temp_degc), len(soc))``.
    Resistances in ohm, time constants in s, capacitances in F.  Between nodes
    the log values are linear in SOC and in 1/T (kelvin).
    """

    c_rate: float
    temp_degc: np.ndarray
    soc: np.ndarray
    r0: np.ndarray
    r1: np.ndarray
    tau1: np.ndarray
    r2: np.ndarray
    tau2: np.ndarray

    @property
    def c1(self) -> np.ndarray:
        return self.tau1 / self.r1

    @property
    def c2(self) -> np.ndarray:
        return self.tau2 / self.r2

    def at(self, soc: np.ndarray, temp_degc: np.ndarray) -> dict[str, np.ndarray]:
        """Each parameter at the given SOC and temperature values, row by row."""
        s_index, s_frac = _axis_position(self.soc, np.atleast_1d(soc))
        t_index, t_frac = _axis_position(
            _temp_axis(self.temp_degc), _temp_axis(np.atleast_1d(temp_degc))
        )
        log_nodes = np.log([getattr(self, name) for name in PARAMETERS])
        values = np.exp(_interpolate(log_nodes, s_index, s_frac, t_index, t_frac))
        return dict(zip(PARAMETERS, values, strict=True))


@dataclass(frozen=True)
class FitDiagnostics:
    """What a fit did, for plots and checks.  Not part of the LUT.

    ``pulses`` has one row per fitted pulse: ``temp_degc`` (test setpoint),
    ``source_file``, ``pulse_id``, ``soc`` and ``cell_temp_degc`` (at pulse
    start), ``v2_start_v`` (the fitted leftover voltage), ``rmse_pulse_mv``
    and ``rmse_rest_mv``.  ``rows`` has every fitted row, with the measured
    ``Voltage`` and the model's ``simulated`` voltage.  ``nodes_at_bound``
    counts, per parameter, the nodes that ended on a bound.  ``status`` and
    ``iterations`` come from IPOPT.
    """

    pulses: pl.DataFrame
    rows: pl.DataFrame
    nodes_at_bound: dict[str, int]
    status: str
    iterations: int


@dataclass(frozen=True)
class _Window:
    """One pulse window, ready for the fit.  Row 0 is the pre-pulse row."""

    frame: pl.DataFrame
    time: np.ndarray
    current: np.ndarray
    voltage: np.ndarray
    ocv_change: np.ndarray  # ocv(soc) - ocv(soc at row 0), from the curve
    interpolation: ca.DM  # rows x nodes: each row's weights on its 4 nodes
    weight: np.ndarray  # for rows 1 onward
    rest_start: int  # first row after the last pulse row


def _window(
    frame: pl.DataFrame,
    curve: pl.DataFrame,
    soc_nodes: np.ndarray,
    temp_nodes: np.ndarray,
) -> _Window:
    soc = frame["soc"].to_numpy()
    s_index, s_frac = _axis_position(soc_nodes, soc)
    t_index, t_frac = _axis_position(
        _temp_axis(temp_nodes), _temp_axis(frame["Battery_Temp_degC"].to_numpy())
    )
    # Node (t, s) is entry t * len(soc_nodes) + s of a parameter's node vector.
    n, n_s = len(soc), len(soc_nodes)
    rows, cols, vals = [], [], []
    for dt, wt in ((0, 1 - t_frac), (1, t_frac)):
        for ds, ws in ((0, 1 - s_frac), (1, s_frac)):
            rows.append(np.arange(n))
            cols.append((t_index + dt) * n_s + s_index + ds)
            vals.append(wt * ws)
    interpolation = coo_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(n, len(temp_nodes) * n_s),
    )
    on = frame["on"].to_numpy()[1:]
    # The pulse and the rest after it count equally, whatever their row counts.
    weight = np.where(on, 1 / np.sqrt(on.sum()), 1 / np.sqrt((~on).sum()))
    return _Window(
        frame=frame,
        time=frame["Time"].to_numpy(),
        current=frame["Current"].to_numpy(),
        voltage=frame["Voltage"].to_numpy(),
        ocv_change=ocv(curve, soc) - ocv(curve, soc[:1]),
        interpolation=ca.DM(interpolation.tocsc()),
        weight=weight,
        rest_start=int(np.flatnonzero(frame["on"].to_numpy())[-1]) + 1,
    )


def _window_voltage(window: _Window, log_nodes: list[ca.MX], v2_start: ca.MX) -> ca.MX:
    """Model voltage of one window, as a CasADi expression.

    ``log_nodes`` holds one node vector per parameter, in ``PARAMETERS``
    order.  Each row's parameters are its bilinear interpolation of the log
    nodes (SOC, and 1/T), then exp.  The model is the one of ``simulate_2rc``.
    """
    w = window
    r0, r1, tau1, r2, tau2 = (ca.exp(ca.mtimes(w.interpolation, x)) for x in log_nodes)
    # Through the pulse, step row by row.  In the rest after it the current is
    # 0, so each branch only decays: v[n] = v[e] * exp(-sum of dt / tau), with
    # tau following the row temperature.
    e, n = w.rest_start, len(w.time)
    v1, v2 = [ca.MX(0)], [v2_start]
    for i in range(e):
        dt = w.time[i + 1] - w.time[i]
        d1, d2 = ca.exp(-dt / tau1[i]), ca.exp(-dt / tau2[i])
        v1.append(v1[-1] * d1 + r1[i] * (1 - d1) * w.current[i])
        v2.append(v2[-1] * d2 + r2[i] * (1 - d2) * w.current[i])
    dt_rest = ca.DM(np.diff(w.time[e:]))
    decay1 = ca.vertcat(0, ca.cumsum(dt_rest / tau1[e : n - 1]))
    decay2 = ca.vertcat(0, ca.cumsum(dt_rest / tau2[e : n - 1]))
    v1 = ca.vertcat(*v1[:-1], v1[-1] * ca.exp(-decay1))
    v2 = ca.vertcat(*v2[:-1], v2[-1] * ca.exp(-decay2))
    # Row 0 is rested: V_pre = OCV + v2_start, so OCV = V_pre - v2_start.
    ocv_rows = w.voltage[0] - v2_start + ca.DM(w.ocv_change)
    return ocv_rows + ca.DM(w.current) * r0 + v1 + v2


def fit_lut(
    labeled: pl.DataFrame,
    curve: pl.DataFrame,
    c_rate: float,
    smoothing_soc: float,
    smoothing_temp: float,
    soc_nodes: np.ndarray = SOC_NODES,
    temp_nodes: np.ndarray = TEMP_NODES_DEGC,
) -> tuple[Lut, FitDiagnostics]:
    """Fit an R0 + 2RC LUT (SOC x cell temperature) to the qualified pulses at one C-rate.

    One-stage fit, all temperatures together, solved with CasADi and IPOPT
    (exact derivatives).  The unknowns are the log parameters at every node,
    plus one ``v2_start`` per pulse: the slow-branch voltage left over from
    what came before (-50 mV to 0, since only discharges come before).  Each
    row takes its parameters from its own ``soc`` and measured
    ``Battery_Temp_degC``.

    The cost is half the sum of squares of:

    * the voltage error of every row after the pre-pulse row, weighted so that
      the pulse and the rest of each window count equally;
    * ``sqrt(smoothing_soc)`` times the second difference of each log
      parameter along SOC;
    * ``sqrt(smoothing_temp)`` times its second derivative along 1/T, scaled
      so that one node step counts as 1.

    The penalties decide the surface between pulses and between tests, and
    continue the trend outside them (straight in log, and in 1/T).

    ``curve`` is the OCV curve for ``ocv``, normally ``data.c20_ocv_curve()``.
    """
    selected = labeled.filter((pl.col("c_rate") == c_rate) & pl.col("qualified"))
    frames = selected.partition_by(["source_file", "pulse_id"], maintain_order=True)
    if not frames:
        raise ValueError(f"no qualified {c_rate} C pulses")
    windows = [_window(frame, curve, soc_nodes, temp_nodes) for frame in frames]
    n_p, n_t, n_s, n_w = len(PARAMETERS), len(temp_nodes), len(soc_nodes), len(windows)
    n_node = n_t * n_s
    n_log = n_p * n_node
    shape = (n_p, n_t, n_s)

    x = ca.MX.sym("x", n_log + n_w)
    log_nodes = [x[p * n_node : (p + 1) * n_node] for p in range(n_p)]
    simulated = [
        _window_voltage(w, log_nodes, x[n_log + k]) for k, w in enumerate(windows)
    ]
    residuals = [
        ca.DM(w.weight) * (v[1:] - ca.DM(w.voltage[1:]))
        for w, v in zip(windows, simulated, strict=True)
    ]

    # 1/T axis in units of the mean node step, so its second derivative is
    # about a plain second difference.  The steps are not exactly equal.
    t_unit = _temp_axis(temp_nodes) / np.mean(np.diff(_temp_axis(temp_nodes)))
    step = np.diff(t_unit)
    before = ca.diag(ca.DM(2 / (step[:-1] * (step[:-1] + step[1:]))))
    after = ca.diag(ca.DM(2 / (step[1:] * (step[:-1] + step[1:]))))
    for nodes in log_nodes:
        grid = ca.reshape(nodes, n_s, n_t)  # column t: the SOC nodes at temperature t
        residuals.append(
            np.sqrt(smoothing_soc)
            * ca.vec(grid[2:, :] - 2 * grid[1:-1, :] + grid[:-2, :])
        )
        second_t = (
            ca.mtimes(grid[:, :-2], before)
            - ca.mtimes(grid[:, 1:-1], before + after)
            + ca.mtimes(grid[:, 2:], after)
        )
        residuals.append(np.sqrt(smoothing_temp) * ca.vec(second_t))
    cost = 0.5 * ca.sumsqr(ca.vertcat(*residuals))

    lower = np.full(n_log + n_w, _V2_START_MIN_V)
    upper = np.zeros(n_log + n_w)
    lower[:n_log], upper[:n_log] = -np.inf, np.inf
    lower_nodes, upper_nodes = (
        lower[:n_log].reshape(shape),
        upper[:n_log].reshape(shape),
    )
    lower_nodes[2], upper_nodes[2] = np.log(_TAU1_RANGE_S)
    lower_nodes[4], upper_nodes[4] = np.log(_TAU2_RANGE_S)

    # R0 starts from the voltage step at each pulse start, divided by the
    # current of that first pulse row (at 0.5 C the current is still rising):
    # per test along SOC, then across the tests along 1/T, flat at the ends.
    start = pl.DataFrame(
        {
            "temp_degc": [w.frame["temp_degc"][0] for w in windows],
            "cell": [w.frame["Battery_Temp_degC"][0] for w in windows],
            "soc": [w.frame["soc"][0] for w in windows],
            "log_r0": [
                np.log((w.voltage[1] - w.voltage[0]) / w.current[1]) for w in windows
            ],
        }
    ).sort("temp_degc", "soc")
    tests = start.partition_by("temp_degc", maintain_order=True)
    per_test = np.array(
        [
            np.interp(soc_nodes, t["soc"].to_numpy(), t["log_r0"].to_numpy())
            for t in tests
        ]
    )
    test_axis = _temp_axis([t["cell"].mean() for t in tests])
    order = np.argsort(test_axis)
    log_r0 = np.array(
        [
            np.interp(_temp_axis(temp_nodes), test_axis[order], per_test[order, i])
            for i in range(n_s)
        ]
    ).T
    x0 = np.concatenate(
        [
            log_r0.ravel(),
            *(np.full(n_node, np.log(_START[name])) for name in PARAMETERS[1:]),
            np.full(n_w, -1e-4),
        ]
    )

    solver = ca.nlpsol(
        "fit_lut",
        "ipopt",
        {"x": x, "f": cost},
        {
            "ipopt.print_level": 0,
            "ipopt.sb": "yes",
            "print_time": False,
            "ipopt.tol": 1e-10,
        },
    )
    solution = np.array(solver(x0=x0, lbx=lower, ubx=upper)["x"]).ravel()
    stats = solver.stats()

    log_values = solution[:n_log].reshape(shape)
    lut = Lut(
        c_rate,
        np.asarray(temp_nodes, float),
        np.asarray(soc_nodes, float),
        *np.exp(log_values),
    )
    voltages = ca.Function("voltages", [x], simulated)(solution)
    if n_w == 1:
        voltages = [voltages]

    pulses, rows = [], []
    for w, v2, v in zip(windows, solution[n_log:], voltages, strict=True):
        model = np.array(v).ravel()
        error_mv = 1000 * (model - w.voltage)[1:]
        on = w.frame["on"].to_numpy()[1:]
        pulses.append(
            {
                "temp_degc": w.frame["temp_degc"][0],
                "source_file": w.frame["source_file"][0],
                "pulse_id": w.frame["pulse_id"][0],
                "soc": w.frame["soc"][0],
                "cell_temp_degc": w.frame["Battery_Temp_degC"][0],
                "v2_start_v": v2,
                "rmse_pulse_mv": float(np.sqrt(np.mean(error_mv[on] ** 2))),
                "rmse_rest_mv": float(np.sqrt(np.mean(error_mv[~on] ** 2))),
            }
        )
        rows.append(
            w.frame.select(
                "temp_degc", "source_file", "pulse_id", "Time", "on", "Voltage"
            ).with_columns(pl.Series("simulated", model))
        )
    # IPOPT is an interior-point method: it comes close to a bound but does not
    # touch it.  Count a node as at a bound when within 0.1 % (1e-3 in log).
    near = 1e-3
    at_bound = (np.abs(solution - lower) < near) | (np.abs(solution - upper) < near)
    diagnostics = FitDiagnostics(
        pulses=pl.DataFrame(pulses),
        rows=pl.concat(rows),
        nodes_at_bound=dict(
            zip(
                PARAMETERS,
                at_bound[:n_log].reshape(shape).sum(axis=(1, 2)).tolist(),
                strict=True,
            )
        ),
        status=stats["return_status"],
        iterations=stats["iter_count"],
    )
    return lut, diagnostics
