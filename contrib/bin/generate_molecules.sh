#!/usr/bin/env bash
here=$(cd -- "$(dirname -- "$0")" && pwd)
exec "${PYTHON:-python3}" "${here}/generate_molecules.py" "$@"
