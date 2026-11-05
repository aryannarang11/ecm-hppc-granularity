"""Fit the final LUT of one C-rate, with all its qualified pulses.

Usage: python scripts/fit_luts.py C_RATE

Uses the smoothing weights from the cross-validation (reports/lambda_tuning.md).
Writes data/luts/{C_RATE}C.pkl: the Lut and the FitDiagnostics.  One fit
peaks at about 6 GB, so fit one C-rate at a time.
"""

import pickle
import sys
import time
from pathlib import Path

from battery_sandbox import data, fit_ecm

LAMBDA_SOC, LAMBDA_T = 3e-2, 1e-4
OUT_DIR = Path(__file__).resolve().parents[1] / "data" / "luts"


def main(c_rate: float) -> None:
    labeled = fit_ecm.label_pulses(
        data.load_fit(), capacity_ah=data.load_manifest()["capacity_ah"][0]
    )
    start = time.time()
    lut, diag = fit_ecm.fit_lut(
        labeled, data.c20_ocv_curve(), c_rate, LAMBDA_SOC, LAMBDA_T
    )
    fit_s = time.time() - start
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with open(OUT_DIR / f"{c_rate:g}C.pkl", "wb") as f:
        pickle.dump({"lut": lut, "diagnostics": diag, "fit_s": fit_s}, f)
    print(
        f"{c_rate:g} C: {diag.status}, {diag.iterations} it, {fit_s:.0f} s, "
        f"{len(diag.pulses)} pulses",
        flush=True,
    )


if __name__ == "__main__":
    main(float(sys.argv[1]))
