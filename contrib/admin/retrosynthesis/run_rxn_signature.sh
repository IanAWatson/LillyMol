#!/bin/bash
# Usage: contrib/admin/retrosynthesis/run_rxn_signature.sh <reversed.smi> <out.txt> <skipped.smi> <first_radius> <last_radius>
# One rxn_signature pass for all radii (-a -O b -P UST:AZUCORS). Output: one row per
# reaction: changed-atom count, ID, then one signature column per radius.
# Reactions that fail to parse are written to <skipped.smi> and the run resumes after them.
set -u
B=${LILLYMOL_HOME:?set LILLYMOL_HOME}/bin/Linux
IN=$1; OUT=$2; SKIP=$3; R0=$4; R1=$5
RADII=""
for ((r=R0; r<=R1; r++)); do RADII="$RADII -r $r"; done
OPTS="-a -O b $RADII -P UST:AZUCORS"
WORK=$(mktemp -d "${OUT}.work.XXXX")
: > "$OUT"; : > "$SKIP"
offset=0
while true; do
  tail -n +$((offset+1)) "$IN" > "$WORK/chunk.smi"
  [ -s "$WORK/chunk.smi" ] || break
  $B/rxn_signature $OPTS "$WORK/chunk.smi" > "$WORK/out.txt" 2> "$WORK/err.log"
  rc=$?
  n=$(wc -l < "$WORK/out.txt")
  cat "$WORK/out.txt" >> "$OUT"
  offset=$((offset+n))
  [ $rc -eq 0 ] && break
  sed -n "$((offset+1))p" "$IN" >> "$SKIP"
  offset=$((offset+1))
done
rm -rf "$WORK"
echo "wrote $(wc -l < "$OUT") rows, skipped $(wc -l < "$SKIP")"
