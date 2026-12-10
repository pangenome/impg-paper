#!/usr/bin/env bash
# Every step on a test subset given as argument (yeast11 or yeast50), all sparsification strategies and formats.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SUB=$1
# impg align filters once and writes the same alignments in every format: PAF, 1ALN, TPA.
# FastGA aligns all pairs in one run (impg rejects --sparsify with FastGA).
for fmt in paf 1aln tpa; do "$HERE/02-align.sh" "$ROOT/input/$SUB.fa" $SUB fastga none $fmt; done
# wfmash aligns only the selected pairs: the sparsification strategies are compared here.
for sp in none giant:0.99 tree:5:2:0.05; do
  for fmt in paf 1aln tpa; do "$HERE/02-align.sh" "$ROOT/input/$SUB.fa" $SUB wfmash "$sp" $fmt; done
done
# syng runs on the S. cerevisiae haplotypes only (user 2026-12-08): the SUB-cer subset when 01-input.sh made one.
SYNG_SUB=$SUB; [ -f "$ROOT/input/$SUB-cer.fa" ] && SYNG_SUB=$SUB-cer
"$HERE/04-syng.sh" "$ROOT/input/$SYNG_SUB.fa" $SYNG_SUB
log "$SUB done"
