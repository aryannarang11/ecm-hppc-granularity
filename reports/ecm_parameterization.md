# ECM Parameterization from HPPC Data

## Summary

We fit an $R_0$ + 2RC equivalent circuit model (ECM) to the HPPC tests of one
18650 cell at five temperatures, and test it against 44 held-out drive cycles. The mean RMS voltage error is 23 mV at 25 °C and 29 mV at 10 °C.
It increases to 114 mV at −20 °C. Two additions to a pulse-only fit made the
largest difference: the low-current SOC step-down discharges between the pulse sets, and a correction of those discharges to account for the effect of current on the cell resistance.

## Data

The data used is the [Panasonic 18650PF dataset](https://data.mendeley.com/datasets/wykht8y7tg/1)
(Kollmeyer, 2018): one 2.9 Ah (rated) cell, tested in a thermal chamber at −20, −10,
0, 10 and 25 °C.

**HPPC test:** At each SOC level (100, 95, 90, 80, ..., 30,
25, 20, 15, 10, 5 %), the test runs five 10 s discharge pulses, at 0.5, 1, 1.9, 3.9 and 5.8 C. A 20 min rest follows each pulse, except the 5.8 C pulse, which has only a 60 s rest before the step-down. After one pulse set is complete, the cell undergoes a 0.87 A (0.29 C) step-down discharge to the next SOC level, followed by 30 min of rest. When a pulse reaches 2.5 V, the test skips the rest of that level. The test ends when a step-down reaches 2.5 V. The C-rates are the measured pulse currents divided by the measured C/20 capacity (2.9949 Ah). The test protocol calls the first four 0.5, 1, 2 and 4 C.

- **Pulses:** We only use pulses that last the full 10 s and have the full 20 min rest afterwards. We do not use the 5.8 C pulses, because their rest is too short. We do not expect this to affect model accuracy significantly, because the drive cycles only exceed 3.9 C 0.1–0.2 % of the time. Data is logged every 0.1 s during the pulse and every 60 s during the rest. Each fit uses 60 (0.5 C) to 37 (3.9 C) pulses over the five temperatures. A higher-current pulse reaches 2.5 V at a higher SOC, so there are fewer of them, and there are no 3.9 C pulses at −20 °C.
- **Step-downs:** Step-downs give the slow RC pair a sustained current to fit. Data is logged every 60 s during the discharge and every 300 s during the rest. Since we only have 60 s data logging during the discharge, we need help from the pulses in bounding the values of $R_0$, $R_1$ and $\tau_1$, which is only possible if we have a pulse on both sides of the step-down. As a result, we only use step-downs that end at or above the lowest pulse SOC of that C-rate/temperature combination. Each fit uses 55 (0.5 C) to 33 (3.9 C) step-downs.

**C/20 discharge (pseudo-OCV profile and cell capacity):** A 25 °C C/20 continuous discharge test gives a pseudo-OCV vs SOC profile as well as the total cell capacity (2.9949 Ah) that is used to define SOC.

**Drive cycles (test only):** UDDS, HWFET, US06, LA92, NN and four
mixed cycles at each temperature: 46 logs. Two logs do not have a measured rest voltage before the cycle starts so those are not used, leaving us with 44 drive cycles for model testing.

See [data/README.md](../data/README.md) for more information about this dataset.

## Model

![R0 + 2RC equivalent circuit](figures/ecm_circuit.svg)

The terminal voltage is

$$
V = \mathrm{OCV}(\mathrm{SOC}) + I R_0 + V_1 + V_2, \qquad
\frac{dV_k}{dt} = \frac{I R_k - V_k}{\tau_k},\ k=1,2
$$

$R_0$ is associated with the instantaneous ohmic loss, the fast branch ($R_1$, $\tau_1$ = 0.1–12 s) is mostly charge transfer, and the slow branch ($R_2$, $\tau_2$ = 30–3600 s) is mostly diffusion.

The current is assumed to be constant between two log rows ($\Delta t$ apart), so the potential drop across each RC pair at each step is given by:

$$
V_k[n+1] = V_k[n]\, e^{-\Delta t/\tau_k} + I[n]\, R_k \left(1 - e^{-\Delta t/\tau_k}\right)
$$

The parameters ($R_0$, $R_1$, $\tau_1$, $R_2$, $\tau_2$) come from look-up tables (LUTs), one per pulse C-rate (0.5, 1, 1.9 and 3.9 C), because cell resistance components can vary with current. Each LUT has a node every 5 % SOC at each of the five test temperatures. To read a parameter p at a given SOC, temperature and current:

1. **SOC and temperature:** ln(p) is interpolated linearly in SOC and in 1/T
   (T in kelvin), in each LUT. The log keeps p positive, and 1/T follows the
   Arrhenius law. The temperature is the measured cell skin temperature.
2. **Current:** ln(p) is interpolated linearly in |I| between the two
   nearest pulse currents (1.45, 2.90, 5.80 and 11.60 A). Outside this range, the nearest LUT is used.

## Fit

One C-rate corresponds to one LUT. Using CasADi/IPOPT based optimization, we solve for the values of the LUT's nodes (indexed by SOC and temperature).
The cost term is built from the error between the predicted and measured voltage values at each given timestep plus a smoothing penalty.

### Pulse windows

A window is defined as the rest row before a pulse, the 10 s pulse, and the 20 min rest after it. The pulse and the rest count equally in the error, regardless of their row counts. Each window also has its own leftover voltage on the slow branch at the start, because the rest duration before the pulses is not sufficient for full voltage relaxation, especially at cold temperatures. We do consider the OCV change during the pulse by using the initial rest voltage as the OCV (minus the leftover slow voltage) and then coulomb counting down the C/20 pseudo-OCV curve.

### Step-down windows

A 10 s pulse cannot show the behavior of an RC branch with time-constant, $\tau$, much larger than 10 s. It can only show that of $R_0$ and the fast RC branch.
The drive cycles have continuous dis/charge steps (0.4–2 A on average over 5 min) and so we need to understand how the cell's voltage will respond during such steps. This is why we use the slow SOC step-down discharges and the following rests in the fitting process. These steps enable us to fit the slow RC branch's parameters. With them, $\tau_2$ at 0.5 and 1 C is 120–470 s (median over SOC 0.2–1), compared with 19–49 s in the pulse-only fits. The pulse-only fits had a lower limit of 9 s on $\tau_2$ (now 30 s), but most final values are far above both limits, so the limit is not the main cause. Each step-down window also has its own leftover voltage on the slow branch at its start, because the 5.8 C pulse runs just before it with only a 60 s rest.

We use only the step-downs that end at or above the lowest pulse (see [Data](#data)).

### Step-down factor

The step-down discharges are all at 0.87 A. We know that total cell resistance can vary with current so we need to account for this when we use the step-downs to fit each LUT. This comes in the form of a scaling factor, which we multiply to $R_0$ and $R_1$ only when predicting the step-down voltage. The factor is defined as:

$$
\frac{(R_0 + R_1) \text{ at 0.87 A}}{(R_0 + R_1) \text{ at the LUT current}}
$$

If we do not use this factor, using an $(R_0 + R_1)$ from a higher current LUT will lead to it being underestimated for a 0.87 A step, making $R_2$ larger to account for the missing potential drop. To calculate this factor, we must first perform a baseline fit of the LUTs without any adjustment. The numerator of the factor then comes from an extrapolated estimation of $(R_0+R_1)$ (using the 0.5–1 C trend down to 0.87 A or 0.29 C) since the step-downs themselves only log data every 60 s. The denominator value comes directly from the baseline LUT values. The factor's value is 1.0–1.1 at 0.5 C and up to 1.7 at 3.9 C and −10 °C (see the table in the [Appendix](#step-down-factor-values)).

### Limits on τ

$\tau_1$ is limited to 0.1–12 s and $\tau_2$ to 30–3600 s. The limits are wide, so that the data sets the values. The lower limit of $\tau_2$ is 2.5 times the upper limit of $\tau_1$, so the two branches stay apart. In each LUT, 2 to 12 of the 210 τ nodes are at a limit.

### Smoothing

Between the data, the LUT has no information. A penalty on the bend of
ln(p) along SOC (with weight $\lambda_{SOC}$) and along 1/T ($\lambda_T$) fills these gaps. $\lambda_T$ is important because the cell heats itself in the drive cycles: in the −20 °C tests, the cell is near −10 °C about half of the time, between two test temperatures. The weights were chosen by cross-validation on the 1 C pulses: remove some SOC levels (for $\lambda_{SOC}$), or one whole temperature (for $\lambda_T$), fit, and score the removed pulses. This gave $\lambda_{SOC}$ = 3e-4 and $\lambda_T$ = 5e-4 (see figure below for hyperparameter tuning trend).

![Score vs λ](figures/lambda_cv.png)

## Results

### Fitted parameters

The heatmap below shows each fitted parameter against SOC and temperature for the 1 C LUT. The color scale is logarithmic, the same as the interpolation and the smoothing. The black line in each row is the lowest pulse. To the left of it, only the smoothing sets the LUT. The other LUT heatmaps can be found in [0.5 C](figures/lut_params_0.5C.png), [1.9 C](figures/lut_params_1.9C.png) and [3.9 C](figures/lut_params_3.9C.png).

![Fitted 1 C LUT against SOC and temperature](figures/lut_params_1C.png)

The figure below shows how the LUT values change with the pulse C-rate.

![LUT values against the pulse C-rate](figures/param_vs_current.png)

The main observations from the above two figures are:

**Over SOC and temperature** (1 C LUT):
- All resistance parameters increase as the temperature decreases. $R_1$, which is expected to be mostly charge-transfer, is the most sensitive to temperature.
- $R_1$ and $R_2$ are smallest at mid SOCs, and they increase in both directions.
- $\tau_1$ is 0.1–3 s, and it increases toward low SOC.
- $\tau_2$ decreases toward high SOC at 25 °C, but increases toward high SOC at −20 °C.

**With C-rate:**
- $R_0$ is fairly constant, as is expected for ohmic losses.
- $R_1$ decreases, most at low temperature (about −60 % from 0.5 to 1.9 C at −20 °C). This agrees with charge transfer (Butler–Volmer). At 25 °C there is no clear trend.
- $R_2$ does not change significantly, aside from SOC 0.9 at −20 °C (at SOC 0.2 and low temperature the values are smoothing only).
- $\tau_1$ and $\tau_2$ have mixed trends with C-rate. At high SOC, both decrease as the C-rate increases. $\tau_2$ also decreases at mid SOC, but not at low SOC. $\tau_2$ stays at least 40 times $\tau_1$ at all C-rates and temperatures, so the two branches stay separate in terms of timescale.

The single parameters are not unique. $R_1$, $R_2$, $\tau_1$ and $\tau_2$ can trade with each other to give the same total voltage drop. When we changed $\lambda_T$ from 5e-4 to 1e-6 in the 1 C fit, $\tau_2$ changed by up to 89 % and $R_2$ by up to 57 %, but the fit error changed by only 0.5 mV. So we judge the model by its voltage, not by its parameter values.

### Fit error

On the fitted HPPC windows, the RMS error is 3–16 mV during the pulses and
2–25 mV during the rests. It increases at low temperature and at high
current. The step-downs increased the error on the pulse windows by up to
about 2 times since the two RC branches must now fit both 10 s pulses and 18 min
discharges. The tables for each C-rate and temperature are in the
[Appendix](#fit-error-values).

### Drive-cycle accuracy

RMS voltage error on the held-out drive cycles (mV):

| Profile | −20 °C | −10 °C | 0 °C | 10 °C | 25 °C |
|---|---|---|---|---|---|
| UDDS | 74 | 47 | 31 | 19 | 14 |
| LA92 | 96 | 58 | 35 | 27 | 20 |
| NN | 161 | 86 | 53 | 23 | 17 |
| US06 | 185 | 112 | 75 | 39 | 26 |
| HWFET | 91 | 66 | 42 | 41 | 35** |
| Cycle_1 | 91 | 52 | –* | 24 | 20 |
| Cycle_2 | 97 | 66 | –* | 29 | 25 |
| Cycle_3 | 127 | 77 | 45 | 30 | 18 |
| Cycle_4 | 107 | 65 | 47 | 30 | 33 |
| **Mean** | **114** | **70** | **47** | **29** | **23** |

*At 0 °C, Cycle_1 and Cycle_2 have no rest data before the start, which prevents us from starting the simulation from a true rest state. As a result, these profiles are skipped.

**Mean RMS voltage error for HWFETa/b profiles.

Measured vs modeled voltage for all profiles at 25 °C is shown below.
The same for other temperatures can be found in `figures/voltage_{T}degC.png`.
The error is largest for US06 and NN, which have the highest currents, and near the end of each cycle, at low SOC.

![Measured and modeled voltage at 25 °C](figures/voltage_25degC.png)

**Effect of each fit change** (mean of Cycle_1 to Cycle_4, mV):

| Fit | −20 °C | −10 °C | 0 °C | 10 °C | 25 °C |
|---|---|---|---|---|---|
| Pulses only | 163 | 123 | 87 | 51 | 47 |
| + step-downs | 158 | 79 | 50 | 31 | 26 |
| + step-down factor | 105 | 65 | 46 | 28 | 24 |

The step-downs help most at −10 to 25 °C. The factor helps most at −20 °C,
where the resistance changes most with the current.

We use Cycle_1 to Cycle_4 because these profiles are built from combining the other standard profiles, meaning we get a fairly representative understanding of the improvement from each fitting method.

## Limitations

- **The cell is nonlinear in current at low temperature:** 1 s after the current stops, the cell recovers up to 31 % less voltage than it dropped 1 s after the current started (−20 °C, 1 C). For our linear 2RC model, including the OCV change, this difference is about 1 %. The probable cause is charge transfer (Butler–Volmer): its resistance is low at high current, where the drop settles, and high near zero current, where the recovery settles. A linear model cannot show this, and more RC branches will not help.
- **The slow loss is longer than $\tau_2$:** At −20 °C, the voltage still increases by ~0.7 mV per 100 s at the end of the 20 min rest, but the fit gives a median $\tau_2$ of 450 s. So part of the slow recovery, probably from solid-state diffusion, is not modelled. At 10 and 25 °C this effect is about 0.
- **Jelly-roll (JR) and skin temperatures differ:** The model assumes a negligible difference between the two. At −20 °C, a model temperature 2–4 °C higher removed 30–45 mV
  of error, so the JR is probably warmer and the skin temperature probably lags behind.
- **No data below the lowest pulse:** Below the lowest pulse SOC measured, the LUT continues the trend via smoothing. The lowest pulse is at 0.32 SOC at −20 °C and 0.08 at 25 °C (1 C). 3.9 C
  has no data at −20 °C. This hinders model performance because we are essentially extrapolating the parameters.
- **Step-down factor is extrapolated to 0.87 A:** No pulses exist at 0.87 A. To calculate the factor, we must extrapolate the value of $(R_0 + R_1)$ down to this current value.
- **The smoothing weights ($\lambda_{SOC}$, $\lambda_T$) were tuned before the step-downs were added.**
- **No extrapolation beyond max C-rate for voltage prediction:** The measured current during the drive cycles exceeds 3.9 C 0.1–0.2 % of the time. We use the parameters from the 3.9 C LUT here since the 5.8 C pulses could not be used due to insufficient rest duration afterwards.

## Assumptions

- **OCV vs SOC profile:** the 25 °C C/20 discharge curve is a good approximation of the OCV at all temperatures (no entropic heat coefficient or hysteresis is considered).
- **Degradation:** No significant degradation over the course of the 3.5 months during which the HPPC, C/20, and drive-cycle tests took place; cell capacity does not change.
- **Start SOC:** HPPC tests start at SOC 1.0. Drive cycles start at the SOC
  of their measured rest voltage looked up on the C/20 pseudo-OCV profile.
- **Temperature:** the parameters follow the measured skin temperature.
- **Current:** between the pulse currents, the log parameters are linear in
  I. Outside them, the nearest LUT is used (no extrapolation). Any regen steps (short charge pulses) use the discharge LUTs.
- **Step-down factor calculation:** the 0.5–1 C trend of $(R_0 + R_1)$ continues down to 0.87 A (0.29 C).
- **Smoothing weights:** chosen through cross-validation using 1 C pulses only, and applicable to all other C-rates.
- **Drive-cycle start:** the cell is fully relaxed at the start, so both RC voltages start at 0.

## Appendix

### Step-down factor values

Median over the step-downs of each fit:

| Fit | −20 °C | −10 °C | 0 °C | 10 °C | 25 °C |
|---|---|---|---|---|---|
| 0.5 C | 1.09 | 1.05 | 1.02 | 1.00 | 0.99 |
| 1 C | 1.35 | 1.18 | 1.07 | 1.02 | 0.98 |
| 1.9 C | 1.68 | 1.38 | 1.19 | 1.14 | 1.05 |
| 3.9 C | – | 1.70 | 1.26 | 1.15 | 1.06 |

### Fit error values

RMS voltage error on the pulse windows (mV), during the 10 s pulse / during
the 20 min rest after it:

| C-rate | −20 °C | −10 °C | 0 °C | 10 °C | 25 °C |
|---|---|---|---|---|---|
| 0.5 C | 11.5 / 16.9 | 7.1 / 9.0 | 5.9 / 9.3 | 6.2 / 9.5 | 3.4 / 2.4 |
| 1 C | 15.9 / 24.7 | 10.5 / 12.8 | 7.9 / 7.4 | 6.7 / 4.8 | 5.7 / 4.0 |
| 1.9 C | 16.3 / 20.4 | 10.5 / 11.7 | 9.8 / 6.9 | 7.0 / 4.5 | 6.6 / 4.2 |
| 3.9 C | – | 9.9 / 14.6 | 10.3 / 8.6 | 6.1 / 6.3 | 5.6 / 5.8 |

RMS voltage error on the step-down windows (mV), during the discharge /
during the rest after it:

| LUT | −20 °C | −10 °C | 0 °C | 10 °C | 25 °C |
|---|---|---|---|---|---|
| 0.5 C | 13.9 / 15.2 | 9.2 / 14.7 | 9.2 / 8.9 | 10.6 / 9.2 | 4.3 / 8.9 |
| 1 C | 13.0 / 14.3 | 8.1 / 14.9 | 5.9 / 7.5 | 3.2 / 4.7 | 4.0 / 8.4 |
| 1.9 C | 14.4 / 31.1 | 7.3 / 21.7 | 5.3 / 8.5 | 3.7 / 5.2 | 2.2 / 2.8 |
| 3.9 C | – | 8.2 / 29.1 | 4.7 / 7.5 | 2.8 / 4.1 | 2.2 / 2.9 |

The fitted leftover voltage at the start of each step-down window is −17 to
−34 mV (median) at 0 to 25 °C, and about 0 at −10 and −20 °C, where the
5.8 C pulse never ran. This agrees with the 5.8 C pulse just before each
step-down.

### Smoothing weight values

Error on the removed 1 C pulses (mV), with 5 % SOC nodes:

| $\lambda_{SOC}$ | 1e-5 | 3e-5 | 1e-4 | **3e-4** | 1e-3 | 3e-3 | 1e-2 | 3e-2 | 1e-1 |
|---|---|---|---|---|---|---|---|---|---|
| Error between SOC levels | 41 | 20 | 9.1 | **8.1** | 8.6 | 8.8 | 9.3 | 10 | 13 |

| $\lambda_T$ | 5e-6 | 5e-5 | **5e-4** | 5e-3 | 5e-2 | 5e-1 | 5 |
|---|---|---|---|---|---|---|---|
| Error between temperatures | 33 | 12 | **11** | 11 | 12 | 13 | 13 |

The $\lambda_{SOC}$ search used $\lambda_T$ = 5e-4, and the $\lambda_T$ search
then found the same value, so the pair is stable.
