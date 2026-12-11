#!/bin/bash
set -euo pipefail
trxn=$1
indir=$2
reactions="${LILLYMOL_HOME}/data/MedchemWizard"
"${trxn}" -r "${reactions}/aryl_acetyl_to_indanone.rxn" -m each -z i -V aryl_acetyl_to_indanone_invalid -o usmi -S aryl_acetyl_to_indanone "${indir}/input.smi"
