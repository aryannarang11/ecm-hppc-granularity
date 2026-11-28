# Impact of HPPC Granularity on Model Accuracy

Information about the model and ECM fitting method can be found in [ecm_parameterization.md](ecm_parameterization.md).

## Question

The HPPC test in this dataset has a pulse set every 5 % SOC near the top and
bottom, and every 10 % in the middle. The pulse sequence at each SOC level takes about 2 hours (measured: 1.9 h for a 5 % step and 2.1 h for a 10 % step, with the pulses, their rests, and the step-down). In reality, to parameterize an ECM more accurately, especially at lower temperatures or for other chemistries (e.g. LFP), BMS and cell testing teams often focus on adding significantly longer rests and more pulses at extreme SOCs. This further increases the total test duration, which can become important when resources are limited or when ECMs have to be parameterized at scale (second-life grading). This leads to a tradeoff between ECM accuracy and number of SOC levels / test duration.

This study measures how the HPPC test granularity changes the ECM voltage error on drive cycles. Granularity is the spacing between SOC levels in the HPPC test. It is not the SOC spacing of the LUT nodes, which stays at 5 %. We investigate three granularity values: 5 % (the test as run), 10 %, and 20 %.

## Method

As previously mentioned, the 5 % case uses all pulse levels. For 10 % and 20 %, we sample pulse levels to create SOC spacings of 10 and 20 % points respectively.

| Granularity | Pulse levels (SOC %) |
|---|---|
| 5 % | 100, 95, 90, 80, …, 30, 25, 20, 15, 10, 5 (all levels) |
| 10 % | 100, 90, 80, …, 20, 10 |
| 20 % | 100, 80, 60, 40, 20 |

Each case uses only the step-downs that follow its own pulse sets. Each case also undergoes its own separate fitting process, although the method does not change (see [Fit](ecm_parameterization.md#fit)). Since the hyperparameter tuning is done separately, each case gets its own $\lambda_{SOC}$ value. $\lambda_T$ stays at 5e-4 in all cases, because the granularity changes only the SOC levels, not the test temperatures.

![λ_SOC cross-validation for each granularity](figures/granularity_cv.png)

| Granularity | $\lambda_{SOC}$ | Error on the removed pulses |
|---|---|---|
| 5 % | 3e-4 | 8.1 mV |
| 10 % | 3e-3 | 7.7 mV |
| 20 % | 1e-3 | 22.2 mV |

## Results

To compare these cases, we calculate the RMS voltage error on all 44 held-out drive cycles and take the mean, giving us a score. One caveat of the original test that impacts the score comparison is that there is no pulse set at 0 % SOC. This means there is a significant difference between the lowest SOC used for each case (see pulse levels vs granularity table in [Method](#method)). For a fair comparison, we should only consider the SOC range that's covered by all three cases. The 20 % levels are a subset of the 10 % and 5 % levels, so the lowest pulse SOC of the 20 % case is always the highest of the three cases for the same C-rate and temperature. So the common range for a specific C-rate and temperature combination is the range above the lowest pulse SOC of the 20 % case. See [Appendix: Low-SOC coverage](#low-soc-coverage) for a figure of the lowest pulse SOC for each C-rate / temperature / test granularity combination. The full cycle error is still calculated to understand the importance of low SOC pulse coverage.

**Mean RMS voltage error (mV, common SOC range / full cycle):**

| Granularity | −20 °C | −10 °C | 0 °C | 10 °C | 25 °C |
|---|---|---|---|---|---|
| 5 % | 109 / 114 | 61 / 70 | 41 / 47 | 26 / 29 | 17 / 23 |
| 10 % | 87 / 94 | 53 / 63 | 37 / 43 | 25 / 31 | 17 / 26 |
| 20 % | 92 / 98 | 54 / 61 | 39 / 44 | 27 / 35 | 18 / 34 |

The 5 % full-cycle values are the drive-cycle results of the [ecm_parameterization](ecm_parameterization.md#drive-cycle-accuracy) report (Drive-cycle accuracy).

The individual RMS voltage error values are shown below:
![Drive-cycle error by HPPC granularity](figures/drive_cycle_errors.png)

The solid part of each bar represents the error over the common SOC range while the hatched part is extra error introduced when using the full cycle.

- **At 10 and 25 °C, the granularity alone has no significant effect:** In the common SOC range, the three cases are within 2 mV of each other. Over the full cycle, however, the 20 % case adds an average of 6–11 mV error to the 5 % case, with a max. increase of 36 mV (Cycle_4 at 25 °C). This difference is due to the extra low SOC coverage that the 5 % case has beyond the lowest pulse of the 20 % case (see [Appendix: Low-SOC coverage](#low-soc-coverage)).
- **At 0 °C and below, the granularity effect is smaller than the model error:** At such temperatures, the model error itself is large (see the limitations in the ECM write-up). The 10 and 20 % cases can even have lower errors than the 5 % case. This may be due to the cases having different $\lambda_{SOC}$ values. This, however, has not been evaluated. The 20 % case also has less low-SOC coverage inside the SOC range of the drive cycles, but its full-cycle error is not higher (see [Appendix: Low-SOC coverage](#low-soc-coverage)).

## Limitations

- **Coarse granularity cases are built from the 5 % test case:** The step-downs discharge 5 % or 10 % of the cell's rated capacity (2.9 Ah), depending on the cell's SOC. For a true 20 % test, the step-down would discharge 20 % of the cell's capacity, providing the fit with more data to identify the slow voltage branch's parameters.
- **At 0 °C and below, the granularity effect is small compared with the model error:** A better model, for example one with a nonlinear charge-transfer term, could show whether the granularity matters at these temperatures.
- **One cell, and one HPPC test at each temperature:** Increasing the cell count would give us more confidence in the conclusions we make.

## Assumptions

The assumptions of the model and the fit are in
[ecm_parameterization.md](ecm_parameterization.md#assumptions). This study
adds:

- **Smoothing weight per case:** $\lambda_{SOC}$ is tuned separately for
  each granularity, at 1 C, on the pulses only. We do this because a true HPPC test with 20 % spacing between its pulse levels would not have access to other pulse levels to get the same hyperparameter value. This can affect the error comparison slightly, as is seen at low temperatures.

## Conclusion

- **At 10 and 25 °C, the spacing between the pulse levels has no significant effect on the drive-cycle accuracy:** In the common SOC range, a 20 % test is as accurate as the 5 % test.
- **At 10 and 25 °C, the lowest pulse level does have an effect:** Over the full cycle, the 20 % case is 6–11 mV worse, because the drive cycles go below its lowest pulse and the LUT nodes in that region are fitted only by the smoothing penalty.
- **At 0 °C and below, the model error is much larger than any granularity effect:** A more accurate model is necessary before the effect of the granularity can be measured at these temperatures.

## Appendix

### Low-SOC coverage

Below the lowest pulse of a LUT, the LUT has no data, and only the smoothing sets it (see [Smoothing](ecm_parameterization.md#smoothing)). So the lowest pulse level of each case can affect the error near the end of each drive cycle, at all temperatures.

![Lowest SOC with data in each LUT](figures/lowest_pulse_soc.png)

- With 20 % granularity, the lowest pulse is at 0.22 SOC or higher, at all temperatures and C-rates. With 5 % granularity, it goes down to 0.08 SOC at 25 °C.
- At 10 and 25 °C, the drive cycles go lower than 0.22 SOC (for example, down to 0.14 SOC at 10 °C). So with 20 % granularity, the end of each cycle relies on the smoothed trend, and the full-cycle error is 6–11 mV higher than with 5 % granularity.
- At 0 °C and below, the drive cycles end at higher SOCs (0.42, 0.32 and 0.23 SOC at −20, −10 and 0 °C), so the gaps between the lowest pulse of each LUT and the end of the cycles are smaller for all granularities. The lowest 0.5 C pulse (and the lowest 1 C pulse at 0 °C) is even at or below the end of the cycles, so these LUTs cover the full cycle. Outside the common range, the 20 % case adds 5–10 mV more error than the 5 % case at 10 and 25 °C, but only −2 to 1 mV at 0 °C and below. This is probably due to the smaller gap in SOC coverage at these temperatures. As a result, we cannot make any clear conclusions regarding the effect of low-SOC coverage on the model accuracy in the cold.
