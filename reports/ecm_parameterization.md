# ECM Parameterization from HPPC Data

## Question

## Data

## Model

## Fit

### Pulses

### Step-down discharges and the step-down factor

### Smoothing weights

## Results

### LUTs

### Drive-cycle accuracy

## Limits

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
- **Smoothing weights:** chosen at 1 C, on the pulses only, and used for all
  C-rates.
