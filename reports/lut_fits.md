## Final LUT fits

**What we fitted.** One R0 + 2RC LUT for each C-rate: 0.5, 1, 1.9 and 3.9 C.
Each LUT covers SOC 0–1 in 5 % steps, at the 5 test temperatures (−20, −10,
0, 10 and 25 °C). Each fit uses all usable pulses of its C-rate from the 5
HPPC tests together: 37 to 60 pulses. 3.9 C has no −20 °C pulses.

The C-rates are the measured pulse currents divided by the measured C/20
capacity (2.9949 Ah). The test protocol calls them 0.5, 1, 2 and 4 C.

**Settings.** λ_SOC = 3e-4 and λ_T = 5e-4 (see
[lambda_tuning.md](lambda_tuning.md)). The 5 % SOC step is close to a real
BMS table. A 1 % step gave the same error on the removed pulses. τ1 is
limited to 0.1–3 s and τ2 to 9–1800 s. Almost no pulse is at one of these limits.

**Fit error.** RMS voltage error on the fitted pulses, pulse / rest, in mV:

| C-rate | −20 °C | −10 °C | 0 °C | 10 °C | 25 °C |
|---|---|---|---|---|---|
| 0.5 C | 6.1 / 9.0 | 3.6 / 5.7 | 3.6 / 4.3 | 4.5 / 3.8 | 2.9 / 2.9 |
| 1 C | 7.5 / 12.3 | 4.5 / 7.1 | 3.7 / 4.4 | 4.6 / 3.5 | 4.2 / 5.2 |
| 1.9 C | 7.8 / 17.2 | 5.3 / 9.4 | 5.1 / 5.9 | 3.8 / 4.5 | 4.6 / 5.2 |
| 3.9 C | – | 6.1 / 15.0 | 4.5 / 9.3 | 3.7 / 7.1 | 4.5 / 6.4 |

The fit has seen these pulses. Between the pulses, the error is larger: about
8 mV between SOC levels and 11 mV between temperatures, at 1 C.

**What the fits show.**

- **The error increases at cold temperatures and with the current.** Most of
  it is in the first seconds of the rest. The model is linear, but the cell
  is not: after the current stops, the cell recovers less than it polarized
  when the current started. More RC branches did not fix this.
- **The resistance goes down as the current goes up**, most at cold
  temperatures. At −20 °C and SOC 0.9, the total resistance is 440, 379 and
  317 mΩ at 0.5, 1 and 1.9 C. A separate LUT for each C-rate includes this
  effect.
- **The slow recovery is not in the model.** At cold temperatures the cell
  still recovers from earlier discharges for more than 20 min. The slow RC
  branch has a time constant of only 9–63 s, so it cannot show this.
- **The single parameters are not unique.** R1, R2, τ1 and τ2 can trade with
  each other and give almost the same voltage. For example, a change of λ_T
  from 1e-6 to 1e-4 changed some parameters by up to 66 %, but the fit error
  by less than 1 mV. So the study must compare voltages, not parameters.

**Limits.**

- **3.9 C at −20 °C has no data.** That part of the LUT is only a trend from
  the warmer tests, and it changes a lot with λ_T.
- **Below the lowest pulse of each test, the LUT only continues the trend.**
  The lowest pulse is at SOC 0.32 at −20 °C and 0.08 at 25 °C (1 C).

**Reproduce.** The LUTs go to `data/luts/` (not in git). Each fit takes 1–4
min and about 6 GB of memory, so fit one C-rate at a time.

```bash
for c in 0.5 1 1.9 3.9; do uv run python scripts/fit_luts.py $c; done
```
