#!/bin/bash
set -euo pipefail
trxn=$1
indir=$2
for stem in ortho_substituents_to_indole meta_substituents_to_isoindole para_substituents_to_isoindole_central para_substituents_to_isoindole_terminal; do
  "$trxn" -r "${LILLYMOL_HOME}/data/MedchemWizard/${stem}.rxn" -m each -z i -V "${stem}_invalid" -o usmi -S "$stem" "$indir/input.smi"
done
