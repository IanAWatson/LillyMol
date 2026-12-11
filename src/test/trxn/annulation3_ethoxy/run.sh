#!/bin/bash
set -euo pipefail
trxn=$1
indir=$2
reactions="${LILLYMOL_HOME}/data/MedchemWizard"
"${trxn}" -r "${reactions}/ethoxy_to_chroman.rxn" -m each -z i -V ethoxy_to_chroman_invalid -o usmi -S ethoxy_to_chroman "${indir}/input.smi"
