#!/bin/bash
set -euo pipefail
trxn=$1
indir=$2
for stem in fused_5_6_to_spiro_5_5 spiro_5_5_to_fused_5_6; do
  "$trxn" -r "${LILLYMOL_HOME}/data/MedchemWizard/${stem}.rxn" -m each -z i -V "${stem}_invalid" -o usmi -S "$stem" "$indir/input.smi"
done
python3 "${LILLYMOL_HOME}/src/test/trxn/fused_spiro/round_trip.py" "$trxn" "$indir/round_trip.smi"
