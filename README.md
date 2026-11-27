# ECM Parameterization and Impact of HPPC Granularity on Model Accuracy

This repository fits a Thevenin equivalent circuit model (ECM) with two RC pairs to an 18650 NCA cell, and studies how the SOC granularity of the hybrid pulse power characterization (HPPC) test changes the model accuracy. Here, granularity is the SOC spacing between the HPPC pulse levels (5 %, 10 % or 20 %). It is not the SOC spacing of the look-up table (LUT) nodes, which stays at 5 %. A coarser granularity makes the test shorter, but gives less data. We fit R0 + 2RC LUTs from HPPC tests with 5 %, 10 % and 20 % granularity, and score each set on held-out drive cycles.

**Full write-ups:**
- [ECM parameterization](reports/ecm_parameterization.md)
- [HPPC granularity study](reports/hppc_granularity.md)

## Method in short

- **Data:** [Panasonic 18650PF dataset](https://data.mendeley.com/datasets/wykht8y7tg/1) (Kollmeyer, 2018): one cell, HPPC tests and drive cycles at −20, −10, 0, 10 and 25 °C. See [data/README.md](data/README.md) for more information.
- **Model:** R0 + 2RC, one LUT per pulse C-rate (0.5, 1, 1.9, 3.9 C), on a grid of SOC (every 5 %) and temperature (5 test temperatures). Between the nodes, ln(p) of each parameter p is interpolated linearly in SOC and in 1/T. Between the pulse currents, ln(p) is interpolated linearly in I.
- **Fit:** all usable pulses and the low-current step-down discharges of one C-rate in one CasADi/IPOPT problem, with smoothing along SOC and temperature (smoothing weights tuned by cross-validation).
- **Granularity study:** the HPPC test has pulse levels at 100, 95, 90, 80, …, 30, 25, 20, 15, 10 and 5 % SOC, so its smallest SOC spacing is 5 %. The 5 % case uses all of these levels. The 10 % and 20 % cases use only the levels with a 10 % or 20 % spacing: 100, 90, 80, … % and 100, 80, 60, 40, 20 %. Each case also uses the step-down discharges after its own pulse levels. All three cases use the same fit method, with the SOC smoothing weight tuned for each case.
- **Validation:** 44 held-out drive-cycle logs (the dataset has 46, but 2 have no rest data before them).

## ECM Results

The 5 % ECM has a mean RMS voltage error of 23 mV at 25 °C and 29 mV at 10 °C, which increases to 114 mV at −20 °C. See [Drive-cycle accuracy](reports/ecm_parameterization.md#drive-cycle-accuracy).

## HPPC Granularity Study Results

When we consider the SOC range covered by all three cases (solid bars in the figure below), the granularity has no significant impact on the RMS error at 10 and 25 °C (within 2 mV). Over the entire cycle, the 20 % case is 6–11 mV worse on average, and up to 36 mV on single profiles. This is because the 5 % case has pulses below the lowest pulse SOC of the 20 % case. At 0 °C and below, the granularity impact is smaller than the model error itself, possibly because of the nonlinear cell response at low temperature and the difference between the core and surface temperature of the cell (see the [limitations](reports/ecm_parameterization.md#limitations) in the ECM write-up). At these temperatures, the 10 % and 20 % cases are even a little better. The smoothing weight is different for each case, and this can be the cause.

![Drive-cycle error by HPPC granularity](reports/figures/drive_cycle_errors.png)

Mean RMS voltage error over the drive cycles (mV), common SOC range / full cycle:

| Granularity | −20 °C | −10 °C | 0 °C | 10 °C | 25 °C |
|---|---|---|---|---|---|
| 5 % | 109 / 114 | 61 / 70 | 41 / 47 | 26 / 29 | 17 / 23 |
| 10 % | 87 / 94 | 53 / 63 | 37 / 43 | 25 / 31 | 17 / 26 |
| 20 % | 92 / 98 | 54 / 61 | 39 / 44 | 27 / 35 | 18 / 34 |

## Assumptions

See the write-ups: [ECM parameterization](reports/ecm_parameterization.md#assumptions) and [HPPC granularity study](reports/hppc_granularity.md#assumptions).

## Reproduce

Download and save the dataset into `data/raw`. The 25 °C data may need to be moved up a level in order for all temperatures to have the same format. Then, install all the necessary libraries/packages and preprocess the data using the below commands.
```bash
uv sync
uv run python -m ecm_hppc_granularity.data          # build data/processed/ (needs data/raw/)
```

Optional: run the smoothing-weight cross-validation and plot its scores. The
chosen weights are already set in `scripts/fit_luts.py`, so this step is only
needed to check them. The grid has many fits, so it takes a long time.

```bash
uv run python scripts/lambda_cv.py
uv run python scripts/lambda_cv_report.py
```

Fit the LUTs (two passes per granularity; each fit takes up to 7 min and
about 6 GB, so run them one at a time):

```bash
for s in 5 10 20; do
  for c in 0.5 1 1.9 3.9; do uv run python scripts/fit_luts.py $c $s --no-step-down-factor; done
  for c in 0.5 1 1.9 3.9; do uv run python scripts/fit_luts.py $c $s; done
done
```

Score and plot:

```bash
uv run python scripts/drive_cycles.py 5 10 20
uv run python scripts/drive_cycle_figure.py
uv run python scripts/lut_param_figures.py
uv run python scripts/param_vs_current.py
uv run python scripts/lowest_pulse_figure.py
uv run python scripts/test_coverage_figure.py
uv run python scripts/voltage_figures.py
```

Tests (the ones that need the raw data skip without it):

```bash
uv run pytest
```

## Layout

| Folder | Contents |
|---|---|
| `src/ecm_hppc_granularity/` | The package: data loading, ECM fit, shared study code, plot style |
| `scripts/` | The study steps: fit the LUTs, score the drive cycles, make the figures |
| `tests/` | Unit tests, and a test that holds the drive-cycle score |
| `reports/` | The two write-ups and their figures |
| `data/` | Raw and processed data (not in git, see `data/README.md`) |
| `.github/workflows/` | CI: Ruff and pytest on each pull request and each push to `main` |
