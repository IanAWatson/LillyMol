#!/bin/bash
set -euo pipefail
trxn=$1
indir=$2
reactions="${LILLYMOL_HOME}/data/MedchemWizard"
"${trxn}" -r "${reactions}/methylamino_to_indoline.rxn" -m each -z i -V invalid_saturated -o usmi -S saturated "${indir}/input.smi"
"${trxn}" -r "${reactions}/methylamino_to_indole.rxn" -m each -z i -V invalid_unsaturated -o usmi -S unsaturated "${indir}/input.smi"
