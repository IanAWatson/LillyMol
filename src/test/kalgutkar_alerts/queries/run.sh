#!/usr/bin/env bash
set -euo pipefail
python3 "$2/../../run_test.py" "$1"
echo 'Kalgutkar alert controls passed'
