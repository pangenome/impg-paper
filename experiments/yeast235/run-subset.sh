#!/usr/bin/env bash
# Every step on the test subset given as argument (yeast3 or yeast9), all sparsification strategies and formats.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SUB=$1
for sp in none giant:0.99 tree:5:2:0.05; do
  "$HERE/02-align.sh" "$ROOT/input/$SUB.fa" $SUB "$sp" paf
  "$HERE/02-align.sh" "$ROOT/input/$SUB.fa" $SUB "$sp" 1aln
  "$HERE/03-tpa.sh" $SUB "$sp"
done
"$HERE/04-syng.sh" "$ROOT/input/$SUB.fa" $SUB
log "$SUB done"
