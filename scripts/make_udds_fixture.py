"""Write the fixture of the drive-cycle score test.

Usage: python scripts/make_udds_fixture.py

Writes tests/fixtures/udds_25degc_s5.npz: the 5 % granularity LUTs of the four
C-rates (data/luts/), their pulse currents, the C/20 curve, and the first
FIXTURE_S seconds of the 25 degC UDDS log as drive_cycles.py scores it (from
the last rest row, with its start SOC).  Prints the RMS error of that piece,
for EXPECTED_UDDS_RMS_MV in tests/test_fit_ecm.py, and checks that it matches
the simulation in data/drive/sim_s5.parquet.
"""

from pathlib import Path

import numpy as np
import polars as pl

from ecm_hppc_granularity import data, fit_ecm
from ecm_hppc_granularity.hppc_study import C_RATES, LOAD_A, load_luts, pulse_currents

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "tests" / "fixtures" / "udds_25degc_s5.npz"
TEMP_DEGC, CYCLE = 25, "UDDS"
FIXTURE_S = 600.0


def main() -> None:
    capacity_ah = data.load_manifest()["capacity_ah"][0]
    score = pl.read_parquet(ROOT / "data" / "drive" / "scores_s5.parquet").filter(
        (pl.col("temp_degc") == TEMP_DEGC) & (pl.col("cycle") == CYCLE)
    )
    source_file, soc_start = score["source_file"][0], score["soc_start"][0]
    log = (
        data.load_validation()
        .filter(pl.col("source_file") == source_file)
        # Kept: the last rest row and all rows after it, as in drive_cycles.py.
        .filter((pl.col("Current").abs() > LOAD_A).cum_max().shift(-1, fill_value=True))
    )
    log = log.filter(pl.col("Time") <= log["Time"][0] + FIXTURE_S)
    t, i, v, ah, temp = (
        log[c].to_numpy()
        for c in ("Time", "Current", "Voltage", "Ah", "Battery_Temp_degC")
    )
    soc = soc_start + (ah - ah[0]) / capacity_ah
    luts = load_luts(5)
    by_rate = pulse_currents()
    currents = np.array([by_rate[c] for c in C_RATES])
    curve = data.c20_ocv_curve()
    sim = fit_ecm.simulate_rc(
        t,
        i,
        fit_ecm.ocv(curve, soc),
        **fit_ecm.lut_set_at(luts, currents, soc, temp, i),
    )
    rms_mv = float(1000 * np.sqrt(np.mean((sim - v) ** 2)))
    full = pl.read_parquet(ROOT / "data" / "drive" / "sim_s5.parquet").filter(
        pl.col("source_file") == source_file
    )
    assert np.allclose(full["simulated"].to_numpy()[: len(sim)], sim, atol=1e-9)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        OUT,
        time=t,
        current=i,
        voltage=v,
        cell_temp_degc=temp,
        soc=soc,
        curve_soc=curve["soc"].to_numpy(),
        curve_ocv_v=curve["ocv_v"].to_numpy(),
        currents_a=currents,
        c_rates=np.array(C_RATES),
        temp_nodes_degc=luts[0].temp_degc,
        soc_nodes=luts[0].soc,
        r0=np.stack([lut.r0 for lut in luts]),
        r=np.stack([lut.r for lut in luts]),
        tau=np.stack([lut.tau for lut in luts]),
    )
    print(f"wrote {OUT} ({OUT.stat().st_size / 1000:.0f} kB): {len(t)} rows")
    print(f"RMS error {rms_mv:.5f} mV (matches data/drive/sim_s5.parquet)")


if __name__ == "__main__":
    main()
