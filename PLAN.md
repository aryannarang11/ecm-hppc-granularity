# Artifact 0: HPPC LUT-Granularity Study

## Goal
Quantify how LUT (look-up table) grid resolution for ECM parameters (R0, R1, C1
indexed by SOC and temperature) trades off against voltage-prediction accuracy
on unseen data. Output: one plot (RMSE vs. grid spacing, per temperature) plus
a tested, CI'd Python package.

## Data
Kollmeyer Panasonic 18650PF dataset (UW-Madison, public, Mendeley DOI
10.17632/wykht8y7tg.1):
- HPPC pulses at -20°C, -10°C, 0°C, 10°C, 25°C — used to build the LUT.
  There is no 40°C in this dataset; those five are every ambient tested.
- Every drive cycle at each temperature — held out, untouched until
  validation.  The fit only reads HPPC pulses, so there is no reason to hold
  out just one cycle: 46 logs in total (US06, HWFET, UDDS, LA92, NN, plus the
  four mixed Cycle_1..4), giving a per-cycle RMSE rather than one number.
- Excluded: the "Trise" folders (chamber drifts, so no single ambient
  temperature) and the long contiguous multi-cycle logs (they repeat data the
  split files already hold).

## Steps

1. **Pull the HPPC pulses and one held-out drive cycle.**
   Download the dataset. Keep the drive-cycle logs completely separate from
   the HPPC pulse files — nothing from them should touch the fitting step.

2. **Extract R0/R1/C1 from each pulse.**
   Instantaneous voltage drop → R0. Exponential relaxation fit on the pulse
   recovery → R1/C1. Wrap this as a tested function, not a notebook cell.

3. **Fit a continuous surface over the sparse points.**
   Spline or low-order polynomial fit of R0(SOC,T), R1(SOC,T), C1(SOC,T)
   through the pulse-derived points. Real HPPC data is only measured at
   ~5–10% SOC steps and a handful of temperatures — this surface is what
   makes a fine-grained sweep possible at all.

4. **Discretize the surface at each candidate grid.**
   Sample the fitted surface at 20% / 10% / 5% / 1% SOC steps (and however
   many temperature levels the data actually supports) to build each
   candidate LUT.

5. **Run each LUT forward on the held-out drive cycle.**
   Simulate terminal voltage with each LUT granularity against the untouched
   drive-cycle log. Compute RMSE against the real measured voltage.

6. **Plot RMSE vs. granularity.**
   One line per temperature, x-axis = SOC grid spacing, y-axis = held-out
   voltage RMSE. This is the README figure. Watch for a curve that stops
   improving or wiggles at the fine end — that's a real finding about
   interpolation noise, not a bug, and worth noting if it happens.

7. **Wrap it in a tested, CI'd package.**
   - Unit test the pulse-extraction function against a synthetic pulse with
     a known analytic R0/R1/C1.
   - Add one regression fixture pinning the expected RMSE (within tolerance)
     at a fixed granularity.
   - Wire lint (Ruff) + tests (pytest) into GitHub Actions.
   - `uv_build` as the build backend; `uv version --bump patch` for releases.

## Notes
- Current (C-rate) likely won't get its own granularity axis — most HPPC
  protocols only pulse at 2–4 fixed C-rates, so report it as a fixed small
  table rather than a sweep.
- No dedicated paper found doing exactly this granularity sweep (checked
  Sept 2026) — closest related work is general ECM parameter-identification
  and LUT literature, plus a sensitivity-analysis paper on which ECM
  parameters matter most. Worth a deeper literature check before writing
  the README, since open web search doesn't reach paywalled IEEE papers.



  # things to fix (9/23)
  1. remove single line load functions and replace with summary file creation for fit and validation dfs
  2. use pytest fixture maybe?
  3. add explanations to holdout length = 46
  4. move data to data/raw/ folder, make 25C data folder in the same format as others, update all code to match these changes
