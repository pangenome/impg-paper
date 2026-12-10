#!/usr/bin/env bash
# Make the yeast50 all-vs-all FastGA PAF (no sparsification) with the yeast235 pipeline impg (9f45c01),
# the same way yeast235/scripts/02-align.sh made the yeast11 PAF, but under ci-tmp/coitrees.
# Run on lambda01. Writes $W/align/yeast50/{aln/alignments.paf,prof/,done}.
set -euxo pipefail
R=/mnt/nvme3n1/guarracino/impg-paper/yeast235
W=$R/ci-tmp/coitrees
out=$W/align/yeast50
mkdir -p "$out" "$W/tmp"
echo "[$(date -Is)] start yeast50 align, impg=$R/impg-9f45c01/target/release/impg"
"$R/scripts/prof.sh" align "$out" "$R/impg-9f45c01/target/release/impg" align \
  --sequence-files "$R/input/yeast50.fa" --format paf --aligner fastga --sparsify none \
  -o "$out/aln" --temp-dir "$W/tmp" -t 32 -v 2
ls -la "$out/aln"
md5sum "$out/aln/alignments.paf" | tee "$out/alignments.paf.md5"
wc -l "$out/aln/alignments.paf"
echo "[$(date -Is)] end yeast50 align"
touch "$out/done"
