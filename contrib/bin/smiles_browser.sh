#!/usr/bin/env bash

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Needs rdkit. Set PYTHON to an interpreter that has it, as for run_python.sh.
PYTHON="${PYTHON:-python3}"
if ! "${PYTHON}" -c "import rdkit" 2>/dev/null ; then
  echo "${PYTHON} cannot import rdkit. Activate a virtual environment that has it, or set PYTHON" >&2
  echo "to its interpreter. See docs/macOS.md, section 'Python environment'." >&2
  exit 1
fi

tmpdir="$(mktemp -d "${TMPDIR:-/tmp}/smiles_browser.XXXXXX")"
html="${tmpdir}/smiles_browser.html"

"${PYTHON}" "${SCRIPT_DIR}/smiles_browser.py" "$@" -o "${html}"

if [[ ! -s "${html}" ]] ; then
  echo "Did not create html" >&2
  exit 1
fi

if [[ "$(uname -s)" == "Darwin" ]] ; then
  open "${html}"
else
  xdg-open "${html}"
fi
