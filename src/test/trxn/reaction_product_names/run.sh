#!/bin/bash
set -euo pipefail
trxn=$1
indir=$2
for stem in arylacetamide_to_oxindole n_alkylbenzamide_to_isoquinolinone aniline_to_1h_indole aniline_to_3h_indole; do
  "$trxn" -r "${LILLYMOL_HOME}/data/MedchemWizard/${stem}.rxn" -m each -z i -V "${stem}_invalid" -o usmi -S "$stem" "$indir/input.smi"
done
