#!/usr/bin/env bash
# All truth variants on the experiment's 7,191 regions (one choice changed at a time against the base: asm20, flank 1000,
# coverage 0.9, insertion cap 100 kb, inversions spanning).
set -euxo pipefail
source "$(dirname "$0")/config.sh"
D=$(dirname "$(readlink -f "$0")")
log "start truth variants"
while read v dir F COV GAP NOINV PRIM; do
  [ -s $R/truthv/$v.tsv ] || taskset -c $CORES python3 -I $D/truthv.py $W/scripts $W/regions/regions.tsv $dir $R/truthv/$v.tsv $F $COV $GAP $NOINV $PRIM 2> $R/truthv/$v.log &
done <<EOV
base $W/truth 1000 0.9 100000 0 1
flank500 $W/truth 500 0.9 100000 0 1
flank2000 $W/truth 2000 0.9 100000 0 1
cov0.5 $W/truth 1000 0.5 100000 0 1
cov0.8 $W/truth 1000 0.8 100000 0 1
cov0.95 $W/truth 1000 0.95 100000 0 1
cov1.0 $W/truth 1000 1.0 100000 0 1
gap20k $W/truth 1000 0.9 20000 0 1
gap50k $W/truth 1000 0.9 50000 0 1
gapnone $W/truth 1000 0.9 none 0 1
noinv $W/truth 1000 0.9 100000 1 1
asm20all $W/truth 1000 0.9 100000 0 0
asm5 $R/aln/asm5 1000 0.9 100000 0 1
wfmash $R/aln/wfmash 1000 0.9 100000 0 0
EOV
wait
# the base variant must reproduce the experiment's truth labels and span_minus_len
cmp <(awk -F'\t' 'NR > 1 {print $1, $2, $3, ($7 == "-" ? "NA" : $7)}' $W/regions/truth.tsv) <(awk -F'\t' 'NR > 1 {print $1, $2, $3, $4}' $R/truthv/base.tsv)
log "base reproduces $W/regions/truth.tsv"
log "end truth variants"
