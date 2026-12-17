#!/usr/bin/env bash
set -euo pipefail
python3 "$2/../run_test.py" "$1"
echo 'Native Hartenfeller tests passed'
