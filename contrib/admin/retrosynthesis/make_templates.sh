#!/bin/bash
# Usage: contrib/admin/retrosynthesis/make_templates.sh <set> <reversed.smi> <signatures.txt> [min_support]
#
# For each radius 1..10, group reactions by signature. The representative of a class is
# its first reaction in input order. Support is the number of input reactions in the class:
# a representative name id1:id2:... stands for its members, so each member counts once.
#
# Output, in the current directory (names are canonical, see README.md):
#   templates_<set>_r<R>.tsv         columns: support, representative_id, reversed_record
#                                    (sorted by support, descending, then ID)
#   selected_<set>_s<S>_r<R>.rsmi    reversed_record representative_id, for representatives
#                                    with support >= S (default S = 2)
set -eu
SET=$1; REV=$2; SIG_ALL=$3; MIN=${4:-2}
# Zero-changing-atom records are excluded from grouping (as in the workflow doc).
SIG=signatures_nonzero_$SET.tmp
awk '$2>0' "$SIG_ALL" > "$SIG"
for R in $(seq 1 10); do
  col=$((R+3))
  # REV: reversed records, "record name". SIG: signature rows, with the name in column 3.
  awk -v col=$col 'BEGIN{OFS="\t"}
    NR==FNR { rec[$2]=$1; next }
    {
      sig = $col
      members = split($3, ids, ":")
      support[sig] += members
      if (!(sig in rep)) rep[sig] = $3
    }
    END { for (s in rep) print support[s], rep[s], rec[rep[s]] }' \
    "$REV" "$SIG" | sort -t$'\t' -k1,1nr -k2,2 > templates_${SET}_r$R.tsv
  awk -F'\t' -v min="$MIN" '$1 >= min { print $3 " " $2 }' templates_${SET}_r$R.tsv \
    > selected_${SET}_s${MIN}_r$R.rsmi
  echo "radius $R: $(wc -l < templates_${SET}_r$R.tsv) templates, $(wc -l < selected_${SET}_s${MIN}_r$R.rsmi) selected"
done
rm -f "$SIG"
