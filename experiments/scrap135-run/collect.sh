#!/usr/bin/env bash
# Copy the cost tables and the small result tables of the scrap135-outgroups run from lambda01 into results/.
# Usage: collect.sh   (on the laptop)
set -euxo pipefail
R=lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235; SUB=scrap135-outgroups
D=$(cd "$(dirname "$0")" && pwd)/results; mkdir -p "$D/prof"
for f in steps.tsv scripts.tsv inputs.tsv region/regions.tsv region/haplotypes.tsv region/recall.tsv region/formats.tsv region/copies.tsv region/cup1.30mer.tsv region/candidates.bed \
  genotype/score/summary.tsv; do
  rsync -a "$R/analysis/$SUB/$f" "$D/$(echo "$f" | tr / .)" || echo "missing $f" >&2
done
for p in align/$SUB/fastga/none/paf align/$SUB/fastga/none/1aln align/$SUB/fastga/none/tpa syng/$SUB-cer; do
  rsync -a "$R/$p/prof/" "$D/prof/$(basename "$p")/" --include='*.summary.tsv' --include='*.time' --exclude='*'
done
rsync -a "$R/ci-tmp/scrap135-run/logs/" "$D/logs/" --include='*.exit' --include='run.log' --include='lane*.log' --exclude='*'
ls -la "$D" "$D/prof" "$D/logs"
