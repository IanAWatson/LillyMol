#!/bin/bash
set -euo pipefail
trxn=$1
indir=$2
reactions="${LILLYMOL_HOME}/data/MedchemWizard"
"${trxn}" -r "${reactions}/n_methylbenzylamine_to_tetrahydroisoquinoline.rxn" -m each -z i -V n_methylbenzylamine_to_tetrahydroisoquinoline_invalid -o usmi -S n_methylbenzylamine_to_tetrahydroisoquinoline "${indir}/input.smi"
