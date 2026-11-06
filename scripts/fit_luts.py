"""Fit the final LUT of one C-rate, with all its qualified pulses.

Usage: python scripts/fit_luts.py C_RATE [TEST_STEP]

TEST_STEP is the HPPC test step in percent (5 = all levels, as tested; 10;
20).  Only 1 C has the 10 and 20 % steps so far: the other 1 C pulses are not
used.  Uses the smoothing weights from the cross-validation
(reports/lambda_tuning.md).  Writes data/luts/{C_RATE}C.pkl (with
_s{TEST_STEP} added when the step is not 5 %): the Lut and the
FitDiagnostics.  One fit peaks at about 6 GB, so fit one LUT at a time.
"""

import pickle
import sys
import time
from pathlib import Path

from lambda_cv import folds

from battery_sandbox import data, fit_ecm

#: lambda_SOC by test step, from the cross-validation at 1 C.
LAMBDA_SOC = {5: 3e-4, 10: 3e-3, 20: 1e-3}
LAMBDA_T = 5e-4
OUT_DIR = Path(__file__).resolve().parents[1] / "data" / "luts"


def main(c_rate: float, test_step: int) -> None:
    labeled = fit_ecm.label_pulses(
        data.load_fit(), capacity_ah=data.load_manifest()["capacity_ah"][0]
    )
    if test_step != 5:
        if c_rate != 1.0:
            raise ValueError("the 10 and 20 % test steps are only set up for 1 C")
        used = folds(labeled, test_step).select("source_file", "pulse_id")
        labeled = labeled.join(used, on=["source_file", "pulse_id"], how="semi")
    start = time.time()
    lut, diag = fit_ecm.fit_lut(
        labeled, data.c20_ocv_curve(), c_rate, LAMBDA_SOC[test_step], LAMBDA_T
    )
    fit_s = time.time() - start
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    step = "" if test_step == 5 else f"_s{test_step}"
    with open(OUT_DIR / f"{c_rate:g}C{step}.pkl", "wb") as f:
        pickle.dump({"lut": lut, "diagnostics": diag, "fit_s": fit_s}, f)
    print(
        f"{c_rate:g} C, test step {test_step} %: {diag.status}, "
        f"{diag.iterations} it, {fit_s:.0f} s, {len(diag.pulses)} pulses",
        flush=True,
    )


if __name__ == "__main__":
    main(float(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 5)
