#!/bin/bash
# Runs retrosynthesis on the chirality-only reaction with -X noop=$MODE and
# checks the no-op message on stderr. The driver compares stdout with out/stdout.
# Arguments from tests.json: $1 executable, $2 indir, $3 outdir, $4 noop mode.
exe=$1
mode=$4
datadir="$(cd "$(dirname "$0")/../data" && pwd)"

"$exe" -S -R 1 -I "$datadir/chirality_only.rsmi" -s -P UST:AZUCORS -u reac \
  -X smirks -X noop="$mode" -a 1 "$datadir/chirality_only_targets.smi" 2> noop_messages.txt
rc=$?
if [ $rc -ne 0 ]; then
  echo "retrosynthesis failed with rc $rc" >&2
  exit $rc
fi

case "$mode" in
  keep)
    if grep -q "no-op decomposition" noop_messages.txt; then
      echo "keep: unexpected no-op message" >&2
      exit 1
    fi
    ;;
  warn)
    grep -q "chirality-only no-op decomposition of t_chir via chirtest R 1 kept" noop_messages.txt || {
      echo "warn: expected 'kept' message missing" >&2
      exit 1
    }
    ;;
  drop)
    grep -q "chirality-only no-op decomposition of t_chir via chirtest R 1 removed" noop_messages.txt || {
      echo "drop: expected 'removed' message missing" >&2
      exit 1
    }
    ;;
  *)
    echo "unknown mode $mode" >&2
    exit 1
    ;;
esac
