#!/bin/bash
set -euo pipefail
trxn=$1
indir=$2
reactions="${LILLYMOL_HOME}/data/MedchemWizard"
"${trxn}" -r "${reactions}/benzamide_to_isoindolinone.rxn" -m each -z i -V benzamide_to_isoindolinone_invalid -o usmi -S benzamide_to_isoindolinone "${indir}/input.smi"
