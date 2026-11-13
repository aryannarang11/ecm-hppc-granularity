## Effect of the HPPC test step

**The question.** The HPPC test has pulse sets every 5 % SOC. A shorter test
could use 10 % or 20 % steps. How much does a coarser step change the
accuracy of the model on the drive cycles?

**The method.**

- **Coarse tests from the 5 % test.** The 10 % step uses only the pulse sets
  at 1.0, 0.9, 0.8, …; the 20 % step only 1.0, 0.8, 0.6, …. Each step uses
  only the step-downs after its own pulse sets. A real coarse test has
  longer step-downs than these.
- **The same fit for all steps** (see [lut_fits.md](lut_fits.md)), with the
  step-down factor. Only λ_SOC changes: 3e-4 (5 %), 3e-3 (10 %) and 1e-3
  (20 %), each chosen by cross-validation for its step
  (`figures/test_step_cv.png`).
- **The score.** RMS voltage error on all 44 scored drive-cycle logs, at the
  5 test temperatures. The model starts at the measured rest voltage.
- **Two scores.** The whole cycle, and only the rows where the 20 % step
  LUTs have pulse data. The second uses the same rows for all three steps.
  So it shows the effect of the grid spacing alone.

**Result.** Mean over the profiles, RMS in mV, whole cycle / rows with data:

| Step | −20 °C | −10 °C | 0 °C | 10 °C | 25 °C |
|---|---|---|---|---|---|
| 5 % | 114.0 / 109.3 | 69.9 / 60.6 | 46.8 / 40.8 | 29.2 / 25.5 | 23.2 / 17.2 |
| 10 % | 94.2 / 87.3 | 62.7 / 52.7 | 43.3 / 37.0 | 31.2 / 25.3 | 26.1 / 17.0 |
| 20 % | 98.4 / 92.1 | 60.9 / 54.1 | 43.5 / 39.2 | 35.1 / 27.0 | 33.8 / 18.4 |

![Drive-cycle error by test step](figures/drive_cycle_errors.png)

The solid part of each bar is the error on the rows with data. The hatched
part goes up to the whole cycle.

**What the results show.**

- **At 10 and 25 °C, a coarse step costs accuracy at low SOC only.** With
  data, the three steps are within 2 mV of each other. Over the whole cycle,
  the 20 % step is 6–11 mV worse. Cycle_4 at 25 °C: 20 mV with data, but 69
  mV over the whole cycle.
- **The cost comes from missing data, not from the grid spacing.** The 20 %
  step has no pulses below 0.22 SOC at 0–25 °C. The 5 % step has pulses down
  to 0.08 at 25 °C (see the figure below). Below its lowest pulse, a LUT only
  continues the trend.
- **At 0 °C and below, the coarse steps are not worse.** There the 10 % and
  20 % steps have a smaller error than the 5 % step. The model error is much
  larger than the effect of the step. The λ_SOC of each step is different,
  and this can also be a cause. We have not checked this.
- **The model error is larger than the test-step effect.** Even with the 5 %
  step, the error is 17 mV at 25 °C on the rows with data. The errors add as
  squares, so a small extra error from a coarse step changes the total
  little.

![Lowest SOC with data in each LUT](figures/lowest_pulse_soc.png)

**What the test could do better.** The test ran its pulses from low to high
current at each level. When a pulse hit the 2.5 V limit, the test skipped the
rest of that level. So the high-current pulses stop at a higher SOC than the
test reached:

![Lowest measured SOC during a pulse or the test](figures/test_coverage.png)

- At 10 °C, the drive cycles go down to 0.14 SOC, but the 3.9 C pulses stop
  at 0.21 (0.26 with a full rest after).
- At −20 °C, every 3.9 C pulse hit 2.5 V at once, so there is no 3.9 C data.
- Shorter pulses or a lower current near 2.5 V could give data at low SOC.
  So could a rest and more low-current pulses after the test reaches 2.5 V.

**Limits.**

- The coarse tests are taken from the 5 % test. A real coarse test has
  longer step-downs, and its cell has a different history.
- The test-step effect is small next to the model error. A better model can
  show a larger effect of the test step.
- One cell, and one test at each temperature.

**Reproduce.** First fit the LUTs of each step (see
[lut_fits.md](lut_fits.md)). Then:

```bash
uv run python scripts/drive_cycles.py 5 10 20
uv run python scripts/drive_cycle_figure.py
uv run python scripts/lowest_pulse_figure.py
uv run python scripts/test_coverage_figure.py
```
