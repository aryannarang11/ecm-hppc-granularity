"""Fit an R0 + n RC equivalent-circuit model to the HPPC pulses in fit.parquet."""

from __future__ import annotations

from dataclasses import dataclass

import casadi as ca
import numpy as np
import polars as pl
from scipy.sparse import coo_matrix

#: SOC nodes of a fitted LUT: 0 to 1 in 5 % steps.  At 1 C, 1/2/5 % node steps
#: gave the same cross-validation error at their best lambda_SOC (3e-2/3e-3/3e-4:
#: 8.4/8.2/8.1 mV), and 5 % is close to a real BMS table.
SOC_NODES = np.linspace(0.0, 1.0, 21)

#: Temperature nodes of a fitted LUT, in degC: the 5 HPPC test temperatures.
#: The data supports no more: inside a test the cell stays within a few degC,
#: and the tests are 10-15 degC apart.  Each row still reads the LUT at its own
#: measured cell temperature.  The cell runs 0.1-0.8 degC above the target, so
#: a node value is the data moved to the target along the 1/T trend.
TEMP_NODES_DEGC = np.array([-20.0, -10.0, 0.0, 10.0, 25.0])

#: The number of RC branches a model may have.
N_RC_RANGE = (1, 3)

#: Default time-constant bounds, in s, one (low, high) per branch: 2RC.
#: tau1 >= 0.1 s, the pulse row spacing.  Otherwise wide, so that the data
#: sets the values: with the step-down windows in the fit, (0.1, 3) / (9,
#: 1800) held 40 of 1680 tau nodes on a bound; with no gap, (0.1, 20) / (20,
#: 3600), 8.  tau2 >= 2.5 * tau1's cap keeps the fast and slow branches
#: apart.  The 3600 s cap stays near the longest rests (20-60 min): beyond
#: them the data cannot separate the slow branch's R from its tau.
TAU_RANGES_S = ((0.1, 12.0), (30.0, 3600.0))

#: Lower bound on the leftover voltage of the slowest branch at a pulse start,
#: in V (the upper bound is 0).  The largest measured leftover is ~13.5 mV
#: (-20 degC).  Without both this and the cap on tau, a huge negative leftover
#: with a huge tau acts as a linear voltage drift through the rest, which the
#: fit then uses.
_V_SLOW_START_MIN_V = -0.05

#: Start value of each branch R, in ohm.  Each tau starts at the geometric
#: middle of its range.  R0 starts from the voltage step at each pulse start.
_R_START_OHM = 0.01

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


#: Step-down windows get pulse ids from here up, apart from the pulses' ids.
STEP_DOWN_ID_START = 10_000


def step_down_windows(
    frame: pl.DataFrame, logs: dict[int, pl.DataFrame], capacity_ah: float
) -> pl.DataFrame:
    """The step-down discharges between the HPPC pulse sets, as fit windows.

    ``frame`` is the HPPC data (``data.load_fit``), ``logs`` the step-down
    logs (``data.step_down_logs``).  One window per gap in an HPPC log, in the
    columns of :func:`label_pulses`:

    1. row 0, the last HPPC row before the gap (about 1 min after the last
       pulse of the set).  It takes the step-down current, which starts about
       1 s later, so the model discharges from row 0 on;
    2. the step-down log's rows in the gap: the discharge (``on``), then the
       rest up to the next HPPC row.  The step-down log writes its first row
       60 s into the discharge, and its last discharge row where the
       discharge ends;
    3. after that last discharge row, an added row 1 ms later with no current,
       so the current does not hold on to the next row 300 s later.  It has
       no measured voltage (it repeats the row before), so ``fitted`` is
       false: the fit gives it no weight.

    ``soc`` continues from row 0 by the shared Ah counter.  ``pulse_id``
    counts from STEP_DOWN_ID_START, ``c_rate`` is null (the caller sets the
    C-rate of the fit the windows join) and ``qualified`` is true.
    """
    windows = []
    for (source_file,), hppc in frame.group_by("source_file", maintain_order=True):
        hppc = hppc.sort("Time")
        log = logs[hppc["temp_degc"][0]]
        time = hppc["Time"].to_numpy()
        for k, g in enumerate(np.flatnonzero(np.diff(time) > _GAP_THRESHOLD_S)):
            gap = log.filter(pl.col("Time").is_between(time[g], time[g + 1], "right"))
            on = (gap["Current"] < -_ON_THRESHOLD_A).to_numpy()
            if not on.any():
                continue
            last = int(np.flatnonzero(on)[-1])
            start = hppc[int(g)]
            current = float(np.median(gap["Current"].to_numpy()[on]))
            off = gap[last].with_columns(
                pl.col("Time") + 1e-3, pl.lit(0.0).alias("Current")
            )
            window = pl.concat(
                [
                    start.select(gap.columns).with_columns(
                        pl.lit(current).alias("Current")
                    ),
                    gap[: last + 1],
                    off,
                    gap[last + 1 :],
                ]
            )
            on = np.r_[False, on[: last + 1], False, on[last + 1 :]]
            fitted = np.ones(len(window), bool)
            fitted[last + 2] = False
            windows.append(
                window.with_columns(
                    pl.lit(hppc["temp_degc"][0]).alias("temp_degc"),
                    pl.lit(source_file)
                    .cast(frame["source_file"].dtype)
                    .alias("source_file"),
                    (
                        start["soc"][0] + (pl.col("Ah") - start["Ah"][0]) / capacity_ah
                    ).alias("soc"),
                    pl.Series("on", on),
                    pl.lit(STEP_DOWN_ID_START + k, pl.UInt32).alias("pulse_id"),
                    pl.lit(None, pl.Float64).alias("c_rate"),
                    pl.lit(True).alias("qualified"),
                    pl.Series("fitted", fitted),
                ).select(
                    "temp_degc",
                    "source_file",
                    *gap.columns,
                    "soc",
                    "on",
                    "pulse_id",
                    "c_rate",
                    "qualified",
                    "fitted",
                )
            )
    return pl.concat(windows)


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


def _check_n_rc(n_rc: int) -> None:
    low, high = N_RC_RANGE
    if not low <= n_rc <= high:
        raise ValueError(f"n_rc must be {low} to {high}, not {n_rc}")


def simulate_rc(
    time: np.ndarray,
    current: np.ndarray,
    ocv: np.ndarray,
    r0: np.ndarray,
    r: np.ndarray,
    tau: np.ndarray,
    v_slow_start: float = 0.0,
) -> np.ndarray:
    """Terminal voltage of an R0 + n RC model, one value per row.

    ``v = ocv + current * r0 + v_1 + ... + v_n``, with discharge current
    negative.  Each RC branch follows ``dv/dt = -v / tau + current / C``,
    where ``C = tau / r``.  The current of a row is held until the next row,
    so each step uses the exact solution for a constant current:
    ``v[n+1] = v[n] * exp(-dt / tau) + r * (1 - exp(-dt / tau)) * current[n]``.
    That handles the mixed 0.1 s / 1 s sampling and the zero-dt rows.

    ``r0`` is a per-row array or a single value.  ``r`` and ``tau`` have one
    row per branch, fastest first, each a per-row array or a single value.
    Each branch starts at 0, except the last (slowest) one, which starts at
    ``v_slow_start``: the voltage left over from what came before.
    """
    time = np.asarray(time, dtype=float)
    n = len(time)
    current, ocv, r0 = (
        np.broadcast_to(np.asarray(x, dtype=float), (n,)) for x in (current, ocv, r0)
    )
    r, tau = (np.asarray(x, dtype=float) for x in (r, tau))
    n_rc = len(r)
    _check_n_rc(n_rc)
    r, tau = (np.broadcast_to(x.reshape(n_rc, -1), (n_rc, n)) for x in (r, tau))
    decay = np.exp(-np.diff(time) / tau[:, :-1])
    step = r[:, :-1] * (1 - decay) * current[:-1]

    v = np.zeros((n_rc, n))
    v[-1, 0] = v_slow_start
    for k in range(n - 1):
        v[:, k + 1] = v[:, k] * decay[:, k] + step[:, k]
    return ocv + current * r0 + v.sum(axis=0)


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
    """R0 + n RC parameters on a grid of SOC x cell temperature, for one C-rate.

    ``r0`` has shape ``(len(temp_degc), len(soc))``.  ``r`` and ``tau`` have
    one such grid per branch, fastest first: shape ``(n_rc, len(temp_degc),
    len(soc))``.  Resistances in ohm, time constants in s, capacitances in F.
    Between nodes the log values are linear in SOC and in 1/T (kelvin).
    """

    c_rate: float
    temp_degc: np.ndarray
    soc: np.ndarray
    r0: np.ndarray
    r: np.ndarray
    tau: np.ndarray

    def __post_init__(self) -> None:
        _check_n_rc(len(self.r))
        if len(self.tau) != len(self.r):
            raise ValueError(f"{len(self.r)} r grids but {len(self.tau)} tau grids")

    @property
    def n_rc(self) -> int:
        return len(self.r)

    @property
    def c(self) -> np.ndarray:
        return self.tau / self.r

    def at(self, soc: np.ndarray, temp_degc: np.ndarray) -> dict[str, np.ndarray]:
        """``r0``, ``r`` and ``tau`` at the given SOC and temperature values, row by row.

        ``r`` and ``tau`` have one row per branch, as ``simulate_rc`` takes them.
        """
        s_index, s_frac = _axis_position(self.soc, np.atleast_1d(soc))
        t_index, t_frac = _axis_position(
            _temp_axis(self.temp_degc), _temp_axis(np.atleast_1d(temp_degc))
        )
        log_nodes = np.log(np.concatenate([self.r0[None], self.r, self.tau]))
        values = np.exp(_interpolate(log_nodes, s_index, s_frac, t_index, t_frac))
        n = self.n_rc
        return {"r0": values[0], "r": values[1 : 1 + n], "tau": values[1 + n :]}


def lut_set_at(
    luts: list[Lut],
    currents: np.ndarray,
    soc: np.ndarray,
    temp_degc: np.ndarray,
    current: np.ndarray,
) -> dict[str, np.ndarray]:
    """``r0``, ``r`` and ``tau`` of each row from one LUT per pulse current.

    ``luts[k]`` was fitted at ``currents[k]`` (A, rising).  Each LUT is read
    at the row's SOC and temperature; then, along the current, the log values
    are interpolated between the two pulse currents on each side of |I|,
    with the weight linear in I, and clamped outside the pulse currents.
    The result is as ``simulate_rc`` takes it.
    """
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


@dataclass(frozen=True)
class FitDiagnostics:
    """What a fit did, for plots and checks.  Not part of the LUT.

    ``pulses`` has one row per fitted pulse: ``temp_degc`` (test setpoint),
    ``source_file``, ``pulse_id``, ``soc`` and ``cell_temp_degc`` (at pulse
    start), ``v_slow_start_v`` (the fitted leftover voltage of the slowest
    branch), ``rmse_pulse_mv`` and ``rmse_rest_mv``.  ``rows`` has every
    fitted row, with the measured ``Voltage`` and the model's ``simulated``
    voltage.  ``nodes_at_bound`` counts, per parameter (``r0``, ``r1``, ...,
    ``tau1``, ...), the nodes that ended on a bound.  ``status`` and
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
    log_fast_factor: np.ndarray  # added to log R0 and the fast log R of each row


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
    # A row with "fitted" false has no measured voltage: no weight.
    fitted = np.ones(len(frame), bool)
    if "fitted" in frame.columns:
        fitted = frame["fitted"].fill_null(True).to_numpy()
    rest = ~on & fitted[1:]
    # The pulse and the rest after it count equally, whatever their row counts.
    weight = np.where(on, 1 / np.sqrt(on.sum()), rest / np.sqrt(rest.sum()))
    return _Window(
        frame=frame,
        time=frame["Time"].to_numpy(),
        current=frame["Current"].to_numpy(),
        voltage=frame["Voltage"].to_numpy(),
        ocv_change=ocv(curve, soc) - ocv(curve, soc[:1]),
        interpolation=ca.DM(interpolation.tocsc()),
        weight=weight,
        rest_start=int(np.flatnonzero(frame["on"].to_numpy())[-1]) + 1,
        log_fast_factor=(
            frame["log_fast_factor"].fill_null(0.0).to_numpy()
            if "log_fast_factor" in frame.columns
            else np.zeros(n)
        ),
    )


def _window_voltage(
    window: _Window,
    log_r0: ca.MX,
    log_r: list[ca.MX],
    log_tau: list[ca.MX],
    v_slow_start: ca.MX,
) -> ca.MX:
    """Model voltage of one window, as a CasADi expression.

    ``log_r0`` is the node vector of log R0; ``log_r`` and ``log_tau`` hold
    one node vector per branch, fastest first.  Each row's parameters are its
    bilinear interpolation of the log nodes (SOC, and 1/T), then exp.  The
    model is the one of ``simulate_rc``.  The window's ``log_fast_factor`` is
    added to log R0 and to the log R of every branch but the slowest.
    """
    w = window
    e, n = w.rest_start, len(w.time)
    dt_rest = ca.DM(np.diff(w.time[e:]))
    starts = [ca.MX(0)] * (len(log_r) - 1) + [v_slow_start]
    fast = ca.DM(w.log_fast_factor)
    shifts = [fast] * (len(log_r) - 1) + [ca.DM.zeros(n)]
    total = ca.DM(w.current) * ca.exp(ca.mtimes(w.interpolation, log_r0) + fast)
    for log_r_k, log_tau_k, v_start, shift in zip(
        log_r, log_tau, starts, shifts, strict=True
    ):
        r = ca.exp(ca.mtimes(w.interpolation, log_r_k) + shift)
        tau = ca.exp(ca.mtimes(w.interpolation, log_tau_k))
        # Through the pulse, step row by row.  In the rest after it the
        # current is 0, so the branch only decays: v[n] = v[e] * exp(-sum of
        # dt / tau), with tau following the row temperature.
        v = [v_start]
        for i in range(e):
            d = ca.exp(-(w.time[i + 1] - w.time[i]) / tau[i])
            v.append(v[-1] * d + r[i] * (1 - d) * w.current[i])
        decay = ca.vertcat(0, ca.cumsum(dt_rest / tau[e : n - 1]))
        total += ca.vertcat(*v[:-1], v[-1] * ca.exp(-decay))
    # Row 0 is rested: V_pre = OCV + v_slow_start, so OCV = V_pre - v_slow_start.
    return w.voltage[0] - v_slow_start + ca.DM(w.ocv_change) + total


def fit_lut(
    labeled: pl.DataFrame,
    curve: pl.DataFrame,
    c_rate: float,
    smoothing_soc: float,
    smoothing_temp: float,
    n_rc: int = 2,
    tau_ranges: tuple[tuple[float, float], ...] = TAU_RANGES_S,
    soc_nodes: np.ndarray = SOC_NODES,
    temp_nodes: np.ndarray = TEMP_NODES_DEGC,
) -> tuple[Lut, FitDiagnostics]:
    """Fit an R0 + n RC LUT (SOC x cell temperature) to the qualified pulses at one C-rate.

    One-stage fit, all temperatures together, solved with CasADi and IPOPT
    (exact derivatives).  The unknowns are the log parameters at every node,
    plus one ``v_slow_start`` per pulse: the voltage of the slowest branch
    left over from what came before (-50 mV to 0, since only discharges come
    before).  The faster branches start at 0: each pulse follows >= 20 min of
    rest, and they decay within that.  Each row takes its parameters from its
    own ``soc`` and measured ``Battery_Temp_degC``.

    ``n_rc`` is the number of RC branches (1 to 3).  ``tau_ranges`` gives the
    (low, high) bounds of each branch's tau in s, fastest first: one range
    per branch, in order and without overlap, so the branches cannot swap.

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
    _check_n_rc(n_rc)
    if len(tau_ranges) != n_rc:
        raise ValueError(f"{len(tau_ranges)} tau ranges for {n_rc} RC branches")
    bounds = np.asarray(tau_ranges, dtype=float)
    if np.any(bounds[:, 0] <= 0) or np.any(bounds[:, 0] >= bounds[:, 1]):
        raise ValueError(f"each tau range needs 0 < low < high: {tau_ranges}")
    if np.any(bounds[1:, 0] < bounds[:-1, 1]):
        raise ValueError(f"tau ranges must be in order, without overlap: {tau_ranges}")

    selected = labeled.filter((pl.col("c_rate") == c_rate) & pl.col("qualified"))
    frames = selected.partition_by(["source_file", "pulse_id"], maintain_order=True)
    if not frames:
        raise ValueError(f"no qualified {c_rate} C pulses")
    windows = [_window(frame, curve, soc_nodes, temp_nodes) for frame in frames]
    # Parameter order in the unknowns: r0, r1 .. rn, tau1 .. taun.
    names = [
        "r0",
        *(f"r{k + 1}" for k in range(n_rc)),
        *(f"tau{k + 1}" for k in range(n_rc)),
    ]
    n_p, n_t, n_s, n_w = len(names), len(temp_nodes), len(soc_nodes), len(windows)
    n_node = n_t * n_s
    n_log = n_p * n_node
    shape = (n_p, n_t, n_s)

    x = ca.MX.sym("x", n_log + n_w)
    log_nodes = [x[p * n_node : (p + 1) * n_node] for p in range(n_p)]
    log_r, log_tau = log_nodes[1 : 1 + n_rc], log_nodes[1 + n_rc :]
    simulated = [
        _window_voltage(w, log_nodes[0], log_r, log_tau, x[n_log + k])
        for k, w in enumerate(windows)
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

    lower = np.full(n_log + n_w, _V_SLOW_START_MIN_V)
    upper = np.zeros(n_log + n_w)
    lower[:n_log], upper[:n_log] = -np.inf, np.inf
    lower_nodes, upper_nodes = (
        lower[:n_log].reshape(shape),
        upper[:n_log].reshape(shape),
    )
    for k, (low, high) in enumerate(np.log(bounds)):
        lower_nodes[1 + n_rc + k], upper_nodes[1 + n_rc + k] = low, high

    # R0 starts from the voltage step at each pulse start, divided by the
    # current of that first pulse row (at 0.5 C the current is still rising):
    # per test along SOC, then across the tests along 1/T, flat at the ends.
    # Pulses only: the step-downs are logged every 60 s.
    fast = [w for w in windows if w.frame["pulse_id"][0] < STEP_DOWN_ID_START]
    start = pl.DataFrame(
        {
            "temp_degc": [w.frame["temp_degc"][0] for w in fast],
            "cell": [w.frame["Battery_Temp_degC"][0] for w in fast],
            "soc": [w.frame["soc"][0] for w in fast],
            "log_r0": [
                np.log((w.voltage[1] - w.voltage[0]) / w.current[1]) for w in fast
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
            np.full(n_rc * n_node, np.log(_R_START_OHM)),
            *(np.full(n_node, np.log(bounds[k]).mean()) for k in range(n_rc)),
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

    values = np.exp(solution[:n_log].reshape(shape))
    lut = Lut(
        c_rate,
        np.asarray(temp_nodes, float),
        np.asarray(soc_nodes, float),
        r0=values[0],
        r=values[1 : 1 + n_rc],
        tau=values[1 + n_rc :],
    )
    voltages = ca.Function("voltages", [x], simulated)(solution)
    if n_w == 1:
        voltages = [voltages]

    pulses, rows = [], []
    for w, v_slow, v in zip(windows, solution[n_log:], voltages, strict=True):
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
                "v_slow_start_v": v_slow,
                "rmse_pulse_mv": float(np.sqrt(np.mean(error_mv[on] ** 2))),
                "rmse_rest_mv": float(
                    np.sqrt(np.mean(error_mv[~on & (w.weight > 0)] ** 2))
                ),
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
                names,
                at_bound[:n_log].reshape(shape).sum(axis=(1, 2)).tolist(),
                strict=True,
            )
        ),
        status=stats["return_status"],
        iterations=stats["iter_count"],
    )
    return lut, diagnostics
