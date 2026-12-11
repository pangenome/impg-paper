#!/usr/bin/env bash
# Every step of the paper on one subset given as argument: yeast12 (quick check) or scrap135-outgroups (paper run).
# Alignments (all sparsification strategies and formats), SYNG index, then the analyses of Figures 2-5 and the supplement.
# An analysis that fails does not stop the next ones: its exit status goes to analysis/SUB/scripts.tsv and the run exits 1 at the end.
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
mkdir -p "$ROOT/analysis/$SUB"
"$HERE/03-index.sh" $SUB
fail=0
for s in 05-region 06-graph 07-fig5 08-genotype; do
  timed "$ROOT/analysis/$SUB/scripts.tsv" $s "$HERE/$s.sh" $SUB || fail=1
done
log "$SUB done: $(awk -F'\t' '{print $1 " exit " $2}' "$ROOT/analysis/$SUB/scripts.tsv" | paste -sd,)"
exit $fail
