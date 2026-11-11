## Final LUT fits

**What we fitted.** One R0 + 2RC LUT for each C-rate: 0.5, 1, 1.9 and 3.9 C.
Each LUT covers SOC 0–1 in 5 % steps, at the 5 test temperatures (−20, −10,
0, 10 and 25 °C). Each fit uses the data of the 5 HPPC tests together:

- **The pulses** of its C-rate: 37 to 60 pulses. 3.9 C has no −20 °C pulses:
  there, every 3.9 C pulse hit the 2.5 V limit at once.
- **The step-down discharges** between the pulse sets: 33 to 55. Each is a
  0.87 A (0.29 C) discharge for 1.5–18 min, then 30 min of rest. They are
  logged every 60 s during the discharge and every 300 s during the rest.

The C-rates are the measured pulse currents divided by the measured C/20
capacity (2.9949 Ah). The test protocol calls them 0.5, 1, 2 and 4 C. The test
also has a 5.8 C pulse at each level, but only a 60 s rest follows it, so no
fit uses it.

**Why the step-downs.** A 10 s pulse cannot show the slow loss under a
sustained current: only R0 and the fast branch respond in 10 s. The drive
cycles have a sustained current (0.4–2 A on average over 5 min). The
step-downs give the slow branch a sustained current to fit.

A step-down is used only when it ends at or above the lowest pulse of that
C-rate and temperature. The 60 s logging cannot split the voltage loss
between R0, R1 and R2. Only the pulses can do that. Without this limit, R0
went up to 0.4–2.7 Ω below the lowest pulse.

**The step-down factor.** The step-downs are at 0.87 A, but they go into the
fits of all four C-rates. The fast resistance R0 + R1 decreases as the
current increases. So in a high C-rate fit, R0 and R1 were too small for a
0.87 A step-down, and R2 took the missing loss. At −20 °C, the median R2 was
259 mΩ at 0.5 C but 378 mΩ at 3.9 C.

So in the step-down rows only, R0 and R1 are multiplied by a factor:
R0 + R1 at 0.87 A divided by R0 + R1 at the fit's pulse current. The values
come from a first fit without the factor. Along the current, log(R0 + R1) is
linear in I; below 1.45 A (the 0.5 C pulse), the 0.5–1 C line continues down
to 0.87 A. R2 gets no factor. The factor (median over the step-downs):

| Fit | −20 °C | −10 °C | 0 °C | 10 °C | 25 °C |
|---|---|---|---|---|---|
| 0.5 C | 1.09 | 1.05 | 1.02 | 1.00 | 0.99 |
| 1 C | 1.35 | 1.18 | 1.07 | 1.02 | 0.98 |
| 1.9 C | 1.68 | 1.38 | 1.19 | 1.14 | 1.05 |
| 3.9 C | – | 1.70 | 1.26 | 1.15 | 1.06 |

**Drive-cycle error** (Cycle 1–4, 5 % step, RMS in mV):

| LUTs | −20 °C | −10 °C | 0 °C | 10 °C | 25 °C |
|---|---|---|---|---|---|
| Without step-downs | 162.5 | 122.8 | 87.3 | 50.5 | 46.6 |
| + step-downs | 157.5 | 78.5 | 49.8 | 30.9 | 25.9 |
| + step-down factor | 105.3 | 65.1 | 46.1 | 28.4 | 24.1 |

**Settings.** λ_SOC = 3e-4 and λ_T = 5e-4 (see
[lambda_tuning.md](lambda_tuning.md)). These were chosen on the pulses only,
before the step-downs were added. The 5 % SOC step is close to a real BMS
table. A 1 % step gave the same error on the removed pulses. τ1 is limited
to 0.1–12 s and τ2 to 30–3600 s. The limits are wide, so that the data sets
the values. τ2 starts at 2.5 × the τ1 limit, so the two branches stay apart.
2 to 12 of the 210 τ nodes of each LUT are at a limit (11 to 16 in the
fits without step-downs, with τ1 0.1–3 s and τ2 9–1800 s).

**Fit error.** RMS voltage error on the fitted pulse windows, in mV: during
the 10 s pulse / during the 20 min rest after it.

| C-rate | −20 °C | −10 °C | 0 °C | 10 °C | 25 °C |
|---|---|---|---|---|---|
| 0.5 C | 11.5 / 16.9 | 7.1 / 9.0 | 5.9 / 9.3 | 6.2 / 9.5 | 3.4 / 2.4 |
| 1 C | 15.9 / 24.7 | 10.5 / 12.8 | 7.9 / 7.4 | 6.7 / 4.8 | 5.7 / 4.0 |
| 1.9 C | 16.3 / 20.4 | 10.5 / 11.7 | 9.8 / 6.9 | 7.0 / 4.5 | 6.6 / 4.2 |
| 3.9 C | – | 9.9 / 14.6 | 10.3 / 8.6 | 6.1 / 6.3 | 5.6 / 5.8 |

On the step-down windows, in mV: during the discharge / during the rest
after it.

| LUT | −20 °C | −10 °C | 0 °C | 10 °C | 25 °C |
|---|---|---|---|---|---|
| 0.5 C | 13.9 / 15.2 | 9.2 / 14.7 | 9.2 / 8.9 | 10.6 / 9.2 | 4.3 / 8.9 |
| 1 C | 13.0 / 14.3 | 8.1 / 14.9 | 5.9 / 7.5 | 3.2 / 4.7 | 4.0 / 8.4 |
| 1.9 C | 14.4 / 31.1 | 7.3 / 21.7 | 5.3 / 8.5 | 3.7 / 5.2 | 2.2 / 2.8 |
| 3.9 C | – | 8.2 / 29.1 | 4.7 / 7.5 | 2.8 / 4.1 | 2.2 / 2.9 |

On the pulse windows, the error (during the pulse and during the rest) is up
to about 2 times the error of the fits without step-downs. For example, at
0.5 C and −20 °C it was 6.1 / 9.0 mV without step-downs. The two RC branches must now
fit both the 10 s pulses and the 18 min discharges. This is a good trade:
the drive-cycle error went down by 20–60 mV at −20 to 25 °C.

**What the fits show.**

- **The slow branch is now slow.** τ2 is 120–470 s at 0.5 and 1 C (median
  over SOC 0.2–1), not 19–49 s as in the fits without step-downs. At 1.9 and 3.9 C,
  τ2 decreases with the temperature, to 32–39 s at 25 °C: the branches split
  the loss differently at each C-rate.
- **R2 now decreases with the C-rate.** Example at −10 °C: 149 mΩ at 0.5 C
  and 113 mΩ at 3.9 C. Part of the slow loss can be charge transfer, which
  decreases with the current. Or the factor is a little too large, because
  the first fit (without the factor) had the step-downs in it. The data
  cannot separate these two causes.
- **The 5.8 C pulse before each step-down leaves a voltage.** It runs just
  before the step-down, with only 60 s of rest. Each step-down window has its
  own fitted leftover voltage on the slow branch. It is −17 to −34 mV
  (median) at 0 to 25 °C, near the expected value, and about 0 at −10 and
  −20 °C, where the 5.8 C pulse never ran. None is at its −50 mV limit.
- **The error increases at cold temperatures.** On the pulse windows, most
  of the error is in the first seconds of the rest. The model is linear, but the cell is
  not: after the current stops, the cell recovers less than it polarized
  when the current started. More RC branches did not fix this.
- **The single parameters are not unique.** R1, R2, τ1 and τ2 can trade with
  each other and give almost the same voltage. In the fits without step-downs, a
  change of λ_T from 1e-6 to 1e-4 changed some parameters by up to 66 %, but
  the fit error by less than 1 mV. So the study must compare voltages, not
  parameters.

**Limits.**

- **No pulse is at 0.87 A.** The factor continues the 0.5–1 C trend from
  1.45 A down to 0.87 A.
- **3.9 C at −20 °C has no data.** That part of the LUT is only a trend from
  the warmer tests, and it changes a lot with λ_T.
- **Below the lowest pulse of each test, the LUT only continues the trend.**
  The lowest pulse is at SOC 0.32 at −20 °C and 0.08 at 25 °C (1 C). See
  `figures/lowest_pulse_soc.png`.
- **λ was not tuned again for the step-down fit.**

**Reproduce.** The LUTs go to `data/luts/` (not in git). Each fit takes 0.5–7
min and about 6 GB of memory, so fit one C-rate at a time. Fit the four
C-rates without the factor first, then with it. For the 10 % and 20 % steps,
change `5` to `10` or `20`.

```bash
for c in 0.5 1 1.9 3.9; do uv run python scripts/fit_luts.py $c 5 --no-step-down-factor; done
for c in 0.5 1 1.9 3.9; do uv run python scripts/fit_luts.py $c 5; done
```
