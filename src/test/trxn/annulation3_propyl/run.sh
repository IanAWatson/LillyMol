#!/bin/bash
set -euo pipefail
trxn=$1
indir=$2
reactions="${LILLYMOL_HOME}/data/MedchemWizard"
"${trxn}" -r "${reactions}/propyl_to_tetralin.rxn" -m each -z i -V propyl_to_tetralin_invalid -o usmi -S propyl_to_tetralin "${indir}/input.smi"
