#!/usr/bin/env bash
# Score the yeast12nd sim 30X genotype-infer outputs of impg 34be92a and a39d01a (speed.sh runs: old.* and new.*) with the Fig. 4a scorer and command
# (yeast235/scripts/genotype_score.py = experiments/yeast235/genotype_score.py, same eval alignments, index, impg and panel as score.cmd).
# Prints both-correct bp over scored bp (Fig. 4a rule: NO_CALL windows counted, windows without a true haplotype interval left out) and over all window bp.
# Run on lambda01: bash 17-rescore-426.sh
set -euxo pipefail
R=/mnt/nvme3n1/guarracino/impg-paper/yeast235; W=$R/ci-tmp/hapseeds; S=$W/speed; G=$R/analysis/yeast12nd/genotype; O=$W/rescore426
SCORER=$R/scripts/genotype_score.py; IMPG=$W/rerun12/impg-a39d01a/target/release/impg
echo "[$(date -Is)] start 17-rescore-426: scorer $SCORER ($(md5sum < $SCORER | cut -c1-32)), impg $IMPG"
md5sum $G/sim.30.mosaic.tsv $S/new.mosaic.tsv $G/sim.30.calls.tsv $S/new.calls.tsv $S/old.mosaic.tsv $S/old.calls.tsv
for run in 34be92a:old a39d01a:new; do
  c=${run%%:*}; n=${run#*:}; mkdir -p $O/$c
  python3 -I $SCORER $IMPG $G/eval/aln/alignments.paf $G/eval/eval.impg $G/eval.fa $G/panel.haplotypes.txt $O/$c/score "sim.30=$S/$n.mosaic.tsv=BBF#1,BBF#2" > $O/$c/score.log 2>&1
  awk -F'\t' -v c=$c 'NR == FNR {if ($1 == "sim.30") {sc = $12; b = $13; f = $14; nc = $11}; next} FNR > 1 {all += $4; if ($5 == "no_call") {ncw++; ncbp += $4}}
    END {printf "%s sim.30: both-correct %d bp; Fig. 4a rule %d scored bp, fraction %s (%.4f), NO_CALL %d scored windows; all %d window bp, fraction %.4f, NO_CALL %d windows %d bp counted\n", c, b, sc, f, b / sc, nc, all, b / all, ncw, ncbp}' \
    $O/$c/score/summary.tsv $O/$c/score/windows.tsv
done
echo "[$(date -Is)] end 17-rescore-426"
