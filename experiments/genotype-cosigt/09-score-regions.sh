#!/usr/bin/env bash
# Score region mosaics of the 9 samples with genotype_score.py (0.001 identity rule) and genotype_qv.py (edit-distance QV).
# Usage: 09-score-regions.sh OUT_DIR MOSAIC_PATTERN   (pattern with SAMPLE in place of the sample name; lambda01, cores 0-31)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
OUT=$1; PAT=$2
G=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-check
Y=$ROOT/analysis/yeast12/genotype
spec=""
for s in sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30; do
  t="BBF#1,BBF#2"; case $s in sra.AIS|pos.AIS.*) t="AIS#1,AIS#2";; pos.S288C.*) t="S288C#0,S288C#0";; esac
  m=${PAT//SAMPLE/$s}; [ -s "$m" ] || { log "missing or empty mosaic $m"; exit 1; }
  spec+="$s=$m=$t "
done
mkdir -p "$OUT"
timed "$OUT/steps.tsv" score python3 -I "$G/scripts/genotype_score.py" "$IMPG" "$Y/eval/aln/alignments.paf" "$Y/eval/eval.impg" "$Y/eval.fa" "$Y/panel.haplotypes.txt" "$OUT/score" "$spec" > "$OUT/score.log" 2>&1
timed "$OUT/steps.tsv" qv "$G/mamba/envs/qv/bin/python" -I "$G/scripts/genotype_qv.py" "$IMPG" "$Y/eval/aln/alignments.paf" "$Y/eval/eval.impg" "$Y/eval.fa" "$Y/panel.haplotypes.txt" "$OUT/qv" "$spec" > "$OUT/qv.log" 2>&1
log "scored $PAT into $OUT"
