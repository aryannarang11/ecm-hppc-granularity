## Choice of the smoothing weights λ_SOC and λ_T

The LUT has a node at every 1 % of SOC, but the HPPC pulses are 5–10 % SOC
apart. A penalty on the bend of each log parameter sets the LUT between the
pulses: λ_SOC along SOC, λ_T along 1/T. The study samples the LUT between the
pulse levels, so λ must give the best voltage there. We chose λ with the HPPC
data only. The drive cycles stay untouched for the validation.

**Method: 4-fold cross-validation over SOC levels (1 C).**

- 56 qualified 1 C pulses: 9, 10, 11, 12 and 14 at −20, −10, 0, 10 and 25 °C.
- The highest and lowest SOC level of each test always stay in the fit, so
  the test measures interpolation, not extrapolation. That leaves 46 inner
  pulses.
- Fold f (0–3) removes inner level i when (i − 1) mod 4 = f, in all tests
  at the same time. Two neighbouring levels are never removed together, and
  each inner pulse is removed exactly once.
- For each λ and fold: fit the LUT without the removed pulses, then calculate
  the voltage of each removed pulse with the LUT fixed. The leftover voltage
  at pulse start is a cell state, not a LUT value, so it is fitted for each
  removed pulse (−50 mV to 0, as in the fit).
- Score = √(mean over the 46 removed pulses of (MSE_pulse + MSE_rest) / 2).
  Each pulse counts once, and its pulse and rest count equally, as in the fit
  cost.
- λ_SOC first (λ_T = 1e-6), then λ_T at the chosen λ_SOC. 48 fits in total,
  each 2 min.

![Score vs λ](figures/lambda_cv.png)

**Results.**

| λ_SOC | 1e-5 | 1e-4 | 1e-3 | 1e-2 | **3e-2** | 1e-1 | 3e-1 | 1 |
|---|---|---|---|---|---|---|---|---|
| Score (mV) | 73.7 | 54.5 | 29.3 | 8.2 | **6.9** | 7.9 | 8.6 | 9.4 |
| Worst pulse (mV) | 259 | 244 | 171 | 35 | **20** | 22 | 24 | 26 |

| λ_T | 1e-7 | **1e-6** | 1e-5 | 1e-4 | 1e-3 |
|---|---|---|---|---|---|
| Score (mV) | 7.1 | **6.9** | 7.2 | 8.7 | 9.5 |

- **λ_SOC = 3e-2.** With a weak penalty the LUT dips between the fitted
  levels. The penalty is on the bend, not the slope, so each level keeps its
  own slope, and the two slopes meet in a dip. Example: at −20 °C, SOC 0.95
  (removed), λ_SOC = 1e-3 gave R0 = 70 mΩ, but 93 and 95 mΩ at the fitted
  neighbours. Too strong a penalty pulls the LUT away from the data, and the
  error rises slowly. Near the minimum the score changes less than 1.3 mV
  from 1e-2 to 1e-1.
- **λ_T = 1e-6.** The score is flat from 1e-7 to 1e-5. This is a weak test of
  λ_T: the folds remove the same levels in all tests, so λ_T is tested only
  through its effect on the SOC fill. Removing a whole temperature would
  test prediction at a new temperature, which the study does not need (the
  drive cycles run at the 5 test temperatures).
- Both λ values were chosen at 1 C and are used for all C-rates.
- The CV ran with the earlier τ bounds (τ1 0.2–6 s, τ2 18–1200 s). The
  bounds were then widened to 0.1–3 s and 9–1800 s; at 1 C this changed the
  fit error by less than 1 mV, so the CV was not repeated.

**Reproduce.** The fold results go to `data/cv/` (not in git). One fit peaks
at about 6 GB of memory, so the script runs the fits one at a time, each in
its own process (about 2 min each). It skips the fits that are already done.

```bash
uv run python scripts/lambda_cv.py
```

```bash
uv run python scripts/lambda_cv_report.py
```
