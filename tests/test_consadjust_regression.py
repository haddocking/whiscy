import filecmp
import os
import subprocess
import sys
from pathlib import Path

import pytest

from . import GOLDEN_DATA_PATH

env = os.environ.copy()
env["PYTHONPATH"] = str(
    Path(Path(__file__).parent.parent, "src"),
)

CONSADJUST_BIN = Path(
    Path(__file__).parent.parent, "src", "whiscy", "cli_consadjust.py"
)


@pytest.mark.regression
@pytest.mark.parametrize(
    "scratch_path", ["scratch_regression_consadjust"], indirect=True
)
# 1HE8_B (BM5) stopped with an IndexError and 1GRN_A (BM5, top-50 alignment)
# got scores different from the C code (issue #78)
@pytest.mark.parametrize("name", ["2SNIE", "1HE8_B", "1GRN_A"])
def test_regression_consadjust(scratch_path, name):
    cons_file = Path(GOLDEN_DATA_PATH, "regression_consadjust", f"{name}.cons")
    acons_file = Path(GOLDEN_DATA_PATH, "regression_consadjust", f"{name}.acons")

    test_prediction_output = Path(scratch_path, "test.prediction")
    cmd_line = (
        f"{sys.executable} {CONSADJUST_BIN} {cons_file} -o {test_prediction_output}"
    )

    result = subprocess.run(
        cmd_line.split(),
        capture_output=True,
        env=env,
        cwd=scratch_path,
    )

    assert result.returncode == 0

    assert filecmp.cmp(test_prediction_output, acons_file)
