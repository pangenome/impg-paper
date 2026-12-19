#!/usr/bin/env bash
# Which of the 495 records that sweepga step 4b rescues on main (label.records.tsv, set "rescued", SyRI labels inv/invtr/none) are
# in the final PAF of the main and A runs of 39-invpr-eval.sh. octopus01. Usage: 41-invpr-rescued.sh SCRIPTDIR > rescued.tsv
set -euxo pipefail
S=$(readlink -f "$1"); W=/moosefs/guarracino/tmp/impg-paper/invpr; L=$S/indel-concordance/results/filter-paths/invtruth/label.records.tsv
echo -e "run\tlabel\trescued_on_main\tin_final_paf"
for r in main A; do
  awk -F'\t' -v r=$r 'FNR == NR {k[$1 FS $3 FS $4 FS $6 FS $8 FS $9 FS $5] = 1; next}
    FNR == 1 {for (i = 1; i <= NF; i++) h[$i] = i; next}
    $h["set"] == "rescued" {n[$h["label"]]++; if (($1 FS $2 FS $3 FS $4 FS $5 FS $6 FS $7) in k) m[$h["label"]]++}
    END {for (x in n) print r "\t" x "\t" n[x] "\t" m[x] + 0}' $W/runs/$r/debug/final.paf $L | sort
done
