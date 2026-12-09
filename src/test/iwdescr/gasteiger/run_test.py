#!/usr/bin/env python3
"""Exercise optional partial-charge descriptors through iwdescr's CLI."""
from pathlib import Path
import math
import subprocess
import sys

exe = str(Path(sys.argv[1]).resolve())
Path("input.smi").write_text("CCO ethanol\nCC(=O)O acetic_acid\nC[NH3+] methylammonium\n")
fields = ["w_maxpartialcharge", "w_minpartialcharge",
          "w_minabspartialcharge", "w_maxabspartialcharge"]


def run(options, source="input.smi"):
    result = subprocess.run([exe, "-B", "quiet"] + options + [source],
                            capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    lines = [line.split() for line in result.stdout.splitlines()]
    header = lines[0]
    return header, {row[0]: dict(zip(header[1:], row[1:])) for row in lines[1:]}


for options in ([], ["-O", "none"], ["-O", "none", "-O", "gasteiger", "-O", "-gasteiger"]):
    header, _ = run(options)
    assert all(field not in header for field in fields), header

header, rows = run(["-O", "none", "-O", "gasteiger"])
assert all(field in header for field in fields)
expected = {
    "ethanol": [0.04022058175, -0.3966637148, 0.04022058175, 0.3966637148],
    "acetic_acid": [0.2996845532, -0.4814334752, 0.2996845532, 0.4814334752],
    "methylammonium": [0.06338932544, -0.3599997344, 0.06338932544, 0.3599997344],
}
for name, values in expected.items():
    for field, value in zip(fields, values):
        assert math.isclose(float(rows[name][field]), value, abs_tol=0.00051), (name, field, rows[name][field])

Path("groups.txt").write_text("gasteiger\n")
file_header, file_rows = run(["-O", "F:groups.txt"])
assert file_header == header and file_rows == rows
all_header, _ = run(["-O", "all"])
assert all(field in all_header for field in fields)

# Unsupported chemistry must not inherit the preceding molecule's values.
Path("unsupported.smi").write_text("CCO ethanol\nCC[Se]CC unsupported\nCCO ethanol_again\n")
_, rows = run(["-O", "none", "-O", "gasteiger"], "unsupported.smi")
assert all(rows["unsupported"][field] == "." for field in fields), rows["unsupported"]
assert rows["ethanol"] == rows["ethanol_again"]

print("Gasteiger descriptor checks passed")
