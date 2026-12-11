#!/bin/bash
set -euo pipefail
trxn=$1
indir=$2
reactions="${LILLYMOL_HOME}/data/MedchemWizard"
"${trxn}" -r "${reactions}/methylthio_to_dihydrobenzothiophene.rxn" -m each -z i -V invalid_saturated -o usmi -S saturated "${indir}/input.smi"
"${trxn}" -r "${reactions}/methylthio_to_benzothiophene.rxn" -m each -z i -V invalid_unsaturated -o usmi -S unsaturated "${indir}/input.smi"
