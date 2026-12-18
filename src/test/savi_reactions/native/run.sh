#!/bin/bash
set -euo pipefail
python3 "$2/../run_test.py" "$1" >&2
printf 'SAVI native reaction checks passed\n'
