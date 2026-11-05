## Choice of the smoothing weights λ_SOC and λ_T

**The problem.** The HPPC pulses are 5–10 % SOC apart, and each test covers
only a few °C. Between these points the LUT has no data. A penalty on bends
fills these gaps: λ_SOC along SOC, λ_T along temperature. If a weight is too
small, the LUT makes large errors between the data. If it is too large, the
LUT moves away from the data.

**The method.** For each weight, we removed some 1 C pulses, fitted the LUT
with the rest, and measured the voltage error on the removed pulses. A good
weight gives a small error. We used the HPPC data only.

- **λ_SOC:** we removed SOC levels between the highest and lowest level of
  each test.
- **λ_T:** we removed one whole test (−10, 0 or 10 °C). This matters because
  the cell heats itself in the drive cycles: at the −20 °C test, it is near
  −10 °C about half of the time, where the LUT has no data.

![Score vs λ](figures/lambda_cv.png)

**Result.** With 5 % SOC nodes:

| λ_SOC | 1e-5 | 3e-5 | 1e-4 | **3e-4** | 1e-3 | 3e-3 | 1e-2 | 3e-2 | 1e-1 |
|---|---|---|---|---|---|---|---|---|---|
| Error between SOC levels (mV) | 41 | 20 | 9.1 | **8.1** | 8.6 | 8.8 | 9.3 | 10 | 13 |

| λ_T | 5e-6 | 5e-5 | **5e-4** | 5e-3 | 5e-2 | 5e-1 | 5 |
|---|---|---|---|---|---|---|---|
| Error between temperatures (mV) | 33 | 12 | **11** | 11 | 12 | 13 | 13 |

With a small weight, the LUT continues the local slope of each data point
too far, and it overshoots between them. Up to the best value, a larger
weight removes this. Above it, the error rises slowly. For λ_T it stops at
about 13 mV: a very large λ_T makes the LUT a straight line in 1/T between
the tests, and that line has a limited error.

**Choice: λ_SOC = 3e-4 and λ_T = 5e-4.** The λ_SOC search used λ_T = 5e-4,
and the λ_T search then found the same value. So the pair is stable.

**SOC node step.** The LUT has a node every 5 % SOC. We also tried 1 % and
2 % nodes, each with its own best λ_SOC:

| Node step | 1 % | 2 % | 5 % |
|---|---|---|---|
| Best λ_SOC | 3e-2 | 3e-3 | 3e-4 |
| Error between SOC levels (mV) | 8.4 | 8.2 | 8.1 |

The error is the same, and the fits take the same time (about 2 min). We
chose 5 % because it is close to a real BMS table. A larger node step needs
a smaller λ_SOC: the same weight acts about step³ times more strongly.

**Limits.**

- The weights were chosen at 1 C only, and are used for all C-rates.
- The temperature test bridges 20 °C, but the drive cycles need only 10 °C.
  So their error between temperatures should be smaller than 11 mV.

**Reproduce.** Results go to `data/cv/` (not in git). Each fit takes about
2 min and 6 GB of memory, so the fits run one at a time.

```bash
uv run python scripts/lambda_cv.py
```

```bash
uv run python scripts/lambda_cv_report.py
```
