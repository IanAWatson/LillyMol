#!/bin/bash
set -euo pipefail
trxn="$(dirname -- "$1")/trxn"
indir=$2
for input in "$indir"/*.smi; do
  stem=$(basename -- "$input" .smi)
  "$trxn" -r "${LILLYMOL_HOME}/data/MedchemWizard/${stem}.rxn" \
    -m each -z i -J numok -M do=0 -V "${stem}_invalid" -o usmi -S "$stem" "$input"
done
