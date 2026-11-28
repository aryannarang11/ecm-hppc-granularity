# Data
## Source & Metadata

[Panasonic 18650PF Li-ion Battery Data](https://data.mendeley.com/datasets/wykht8y7tg/1#folder-df7a873b-ae5f-4a63-ab5c-8f9792b59429)

- Size: 189 MB unpacked, 198 `.mat` files
- A brand new 2.9 Ah cell was tested in a thermal chamber on a Digatron cycler.
- Each `.mat` file holds one test as a MATLAB `meas` struct with these fields:
`TimeStamp`, `Voltage`, `Current`, `Ah`, `Wh`, `Power`, `Battery_Temp_degC`,`Time`, `Chamber_Temp_degC`.

Kollmeyer, Phillip (2018), “Panasonic 18650PF Li-ion Battery Data”, Mendeley Data, V1, doi: 10.17632/wykht8y7tg.1

## Expected layout

Unpack the download into `data/raw/`. The `25degc` folder may have to be moved up one level to follow the same folder structure as the other temperatures. Your `data/` folder should look like:

```
data/
  README.md
  raw/
    -20degC/
    -10degC/
    0degC/
    10degC/
    25degC/
    -20degC Trise/
    -20degC Trise with pause/
    10degC Trise/
    10degC Trise with pause/
    Plot_results.m
    Readme file - desc of tests performed.txt
  processed/
```

## Processed files

`data/processed/` holds three parquet files.
These can be created using:

```bash
uv run python -m ecm_hppc_granularity.data
```

| File | Rows | Contents |
|---|---|---|
| `fit.parquet` | 407,580 | The 5 HPPC pulse logs: the pulses and the rests after them, without the step-downs. The ECM fit also reads the step-down logs and the C/20 discharge directly from `data/raw/`. |
| `validation.parquet` | 3,751,554 | The 46 drive-cycle logs. Used to validate the fitted ECM. |
| `manifest.parquet` | 51 | One row per source log: split, temperature, cycle, start time, row count |

The two splits are disjoint by construction, and the builder refuses to write
if they ever overlap.

Note: SOC was calculated for each HPPC dataset using the C/20 discharge capacity
as the reference capacity. This value was measured in the C/20 charge/discharge
test. The `Readme file - desc of tests performed.txt` suggests this was run
between the 10 break-in cycles and the start of HPPC testing but this was proven
to be inaccurate based on the timestamp in the files, which places this test between
the 10 and 0 degC HPPC tests. We assume that the cell has not aged
significantly enough to considerably reduce the reference capacity.

## Notes from the dataset README

- The five-pulse HPPC data includes pulses at 0.5, 1, 2, 4 and 6C, at 100, 95, 90, ... 10, 5, 0% SOC. The protocol targets 0 % SOC, but the test ends when a step-down reaches 2.5 V, so no pulse set actually runs at 0 % (the lowest SOC reached is 0.05 at 25 degC and 0.25 at -20 degC). The logged file holds the pulses
  only. The discharges between pulses (0.87 A step-downs) are in the
  companion `dis5_10p` files. The LUT fit uses them as extra windows
  (`data.step_down_logs`, see `reports/ecm_parameterization.md`). They are not in
  `fit.parquet`.
- Drive cycles are logged at a 0.1 s time step. Charges and pauses are logged
  more slowly.
- Below 10 degC the drive cycles include no regen, and they stop early: 80 %
  DOD at 0 degC, 70 % at -10 degC, 60 % at -20 degC. So the held-out SOC range narrows as the temperature drops.
- Some drive-cycle data appears twice, in a long contiguous file and again in
  the split single-cycle files. The registry keeps the split files only.
- The cell ages through the campaign. Its 1 C capacity fell from 2.8 Ah to
  2.3 Ah over about 110 cycles. Tests ran 25, 10, 0, -10, -20 degC in that
  order, so the cold results come from a more aged cell.
- For more information, see the `data/raw/Readme file - desc of tests performed.txt` file
