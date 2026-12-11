#!/bin/bash
set -euo pipefail
trxn=$1
indir=$2
reactions="${LILLYMOL_HOME}/data/MedchemWizard"
"${trxn}" -r "${reactions}/benzoic_acid_to_phthalide.rxn" -m each -z i -V benzoic_acid_to_phthalide_invalid -o usmi -S benzoic_acid_to_phthalide "${indir}/input.smi"
