#!/bin/bash
set -euo pipefail
trxn=$1
indir=$2
reactions="${LILLYMOL_HOME}/data/MedchemWizard"
"${trxn}" -r "${reactions}/methoxymethyl_to_isochroman.rxn" -m each -z i -V methoxymethyl_to_isochroman_invalid -o usmi -S methoxymethyl_to_isochroman "${indir}/input.smi"
