#!/usr/bin/env bash
# Every step on a test subset given as argument (yeast7 or yeast50), all sparsification strategies and formats.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SUB=$1
# FastGA aligns all pairs in one run (impg rejects --sparsify with FastGA): PAF and 1ALN.
"$HERE/02-align.sh" "$ROOT/input/$SUB.fa" $SUB fastga none paf
"$HERE/02-align.sh" "$ROOT/input/$SUB.fa" $SUB fastga none 1aln
"$HERE/03-tpa.sh" $SUB fastga none
# wfmash aligns only the selected pairs: the sparsification strategies are compared here.
for sp in none giant:0.99 tree:5:2:0.05; do
  "$HERE/02-align.sh" "$ROOT/input/$SUB.fa" $SUB wfmash "$sp" paf
  "$HERE/03-tpa.sh" $SUB wfmash "$sp"
done
"$HERE/04-syng.sh" "$ROOT/input/$SUB.fa" $SUB
log "$SUB done"
