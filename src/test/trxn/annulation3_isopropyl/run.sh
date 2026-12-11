#!/bin/bash
set -euo pipefail
trxn=$1
indir=$2
reactions="${LILLYMOL_HOME}/data/MedchemWizard"
"${trxn}" -r "${reactions}/isopropyl_to_methylindane.rxn" -m each -z i -V isopropyl_to_methylindane_invalid -o usmi -S isopropyl_to_methylindane "${indir}/input.smi"
"${trxn}" -r "${reactions}/isopropyl_to_methylindene.rxn" -m each -z i -V isopropyl_to_methylindene_invalid -o usmi -S isopropyl_to_methylindene "${indir}/input.smi"
