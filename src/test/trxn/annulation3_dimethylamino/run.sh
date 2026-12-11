#!/bin/bash
set -euo pipefail
trxn=$1
indir=$2
reactions="${LILLYMOL_HOME}/data/MedchemWizard"
"${trxn}" -r "${reactions}/dimethylamino_to_n_methylindoline.rxn" -m each -z i -V dimethylamino_to_n_methylindoline_invalid -o usmi -S dimethylamino_to_n_methylindoline "${indir}/input.smi"
"${trxn}" -r "${reactions}/dimethylamino_to_n_methylindole.rxn" -m each -z i -V dimethylamino_to_n_methylindole_invalid -o usmi -S dimethylamino_to_n_methylindole "${indir}/input.smi"
