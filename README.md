# ECM Parameterization and Impact of HPPC Granularity on Model Accuracy

How does the SOC step of an HPPC test change the accuracy of an equivalent
circuit model (ECM)? This repo fits R0 + 2RC look-up tables (LUTs) from HPPC
tests with 5 %, 10 % and 20 % SOC steps, and scores each set on held-out
drive cycles.

**Full write-up: [reports/hppc_test_step_study.md](reports/hppc_test_step_study.md)**

## Main result

A coarse test step costs accuracy only at low SOC. The cause is that the
coarse test has no pulses there, not that its grid is coarser.

![Drive-cycle error by test step](reports/figures/drive_cycle_errors.png)

Mean RMS voltage error over the drive cycles (mV), whole cycle:

| Test step | −20 °C | −10 °C | 0 °C | 10 °C | 25 °C |
|---|---|---|---|---|---|
| 5 % | 114 | 70 | 47 | 29 | 23 |
| 10 % | 94 | 63 | 43 | 31 | 26 |
| 20 % | 98 | 61 | 44 | 35 | 34 |

- At 10 and 25 °C, on the rows where all three steps have pulse data, the
  error is the same within 2 mV. Over the whole cycle, the 20 % step is
  6–11 mV worse, because of the missing low-SOC pulses.
- At 0 °C and below, the model error is much larger than the effect of the
  test step.

## Method in short

- **Data:** the [Panasonic 18650PF dataset](https://data.mendeley.com/datasets/wykht8y7tg/1)
  (Kollmeyer, 2018): one cell, HPPC tests and drive cycles at −20, −10, 0, 10
  and 25 °C. See [data/README.md](data/README.md).
- **Model:** R0 + 2RC, one LUT per pulse C-rate (0.5, 1, 1.9, 3.9 C), on a
  5 % SOC × temperature grid. Log parameters, linear in SOC and in 1/T.
- **Fit:** all pulses and the low-current step-down discharges of one C-rate
  in one CasADi/IPOPT problem, with smoothing along SOC and temperature
  (weights chosen by cross-validation).
- **Validation:** 44 held-out drive-cycle logs. The fit never reads them.

Section reports: [LUT fits](reports/lut_fits.md),
[smoothing weights](reports/lambda_tuning.md),
[test step](reports/test_step.md).

## Assumptions

- **OCV:** the 25 °C C/20 discharge curve, at all temperatures. No entropic
  term.
- **Capacity:** the measured C/20 capacity (2.9949 Ah) for SOC at all
  temperatures. The cell ages through the campaign.
- **Start SOC:** HPPC tests start at SOC 1.0. Drive cycles start at the SOC
  of their measured rest voltage on the C/20 curve.
- **Temperature:** the parameters follow the measured cell temperature.
- **Current:** between the pulse currents, the log parameters are linear in
  I. Outside them, the nearest LUT is used (no extrapolation). Regen uses the
  discharge LUTs.
- **Pulses used:** only full 10 s pulses that a full 20 min rest follows. The
  5.8 C pulse is not used: only a 60 s rest follows it.
- **Step-downs:** used only when they end at or above the lowest pulse of
  the C-rate. In the step-down rows, R0 and R1 are scaled to the step-down
  current (0.87 A) from the LUT trend along the current.
- **Low SOC:** below the lowest pulse, a LUT only continues the trend
  (smoothing).
- **Coarse tests:** the 10 % and 20 % steps are taken from the 5 % test, with
  shorter step-downs than a real coarse test.
- **Smoothing weights:** chosen at 1 C, on the pulses only, and used for all
  C-rates.

## Reproduce

```bash
uv sync
uv run python -m ecm_hppc_granularity.data          # build data/processed/ (needs data/raw/)
```

Fit the LUTs (two passes per test step; each fit takes up to 7 min and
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
uv run python scripts/lowest_pulse_figure.py
uv run python scripts/test_coverage_figure.py
```

Tests (the ones that need the raw data skip without it):

```bash
uv run pytest
```

## Layout

```
src/ecm_hppc_granularity/   data loading, ECM fit, shared study code, plot style
scripts/               one script per study step
tests/                 unit tests and the drive-cycle score test
reports/               section reports and figures
data/                  raw and processed data (not in git)
```
