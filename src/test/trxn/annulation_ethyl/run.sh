#!/bin/bash
set -euo pipefail
trxn=$1
indir=$2
reactions="${LILLYMOL_HOME}/data/MedchemWizard"
"${trxn}" -r "${reactions}/ethyl_to_indane.rxn" -m each -z i -V invalid_saturated -o usmi -S saturated "${indir}/input.smi"
"${trxn}" -r "${reactions}/ethyl_to_indene.rxn" -m each -z i -V invalid_unsaturated -o usmi -S unsaturated "${indir}/input.smi"
