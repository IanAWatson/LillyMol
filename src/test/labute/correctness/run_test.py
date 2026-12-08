#!/usr/bin/env python3
"""Surface area and charge summaries must use their respective arrays."""
from pathlib import Path
import math
import subprocess
import sys

exe = Path(sys.argv[1]).resolve()
Path("input.smi").write_text("CCO ethanol\n")
area = None
for method, expected in (
        ("Abraham", [0.0267742928, 0.125205487, -0.151979774]),
        ("Gasteiger", [-0.041838486154772384, 0.04022058174908642, -0.3966637147812598]),
        ("GasteigerRdkit", [-0.041838486154772384, 0.04022058174908642, -0.3966637147812598]),
        ("Huckel", [0.0, 0.0, 0.0]),
        ("GasteigerHuckel", [-0.041838486154772384, 0.04022058174908642, -0.3966637147812598])):
    result = subprocess.run([str(exe), "-Q", method, "input.smi"],
                            capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr
    header, row = [line.split() for line in result.stdout.splitlines()]
    values = {key: float(value) for key, value in zip(header[1:], row[1:])}
    if area is None:
        area = values["asa_ASA"]
        assert area > 0.0
    assert math.isclose(values["asa_ASA"], area, rel_tol=1e-6), (method, values)
    for key, value in (("asa_total_abs", sum(abs(x) for x in expected)),
                       ("asa_minval", min(expected)), ("asa_maxval", max(expected))):
        assert math.isclose(values[key], value, rel_tol=1e-5, abs_tol=1e-7), (method, key, values[key], value)

print("Labute charge-array regressions passed")
