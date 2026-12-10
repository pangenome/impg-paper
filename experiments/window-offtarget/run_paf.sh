#!/usr/bin/env bash
# Query the 129 S288C#0 100 kb tiles of yeast11 with impg on FastGA and wfmash PAF (same flags as the syng runs in experiments/syng-seed-filter).
# Usage: run_paf.sh WINDOWS_TSV OUTDIR
set -euxo pipefail
W=$1; O=$2
B=/mnt/nvme3n1/guarracino/impg-paper/yeast235
IMPG=$B/impg-9f45c01/target/release/impg
FA=$B/input/yeast11.fa
mkdir -p "$O"
echo "[$(date -Is)] impg $($IMPG --version)"
for al in fastga wfmash; do
  PAF=$B/align/yeast11/$al/none/paf/aln/alignments.paf
  mkdir -p "$O/$al"
  echo "[$(date -Is)] start $al index"
  $IMPG index -a "$PAF" -i "$O/$al/aln.impg" -t 8 2> "$O/$al/index.err"
  awk -F'\t' '$5=="tile"{print NR-1"\t"$1}' "$W" | while IFS=$'\t' read -r i win; do
    $IMPG query -a "$PAF" -i "$O/$al/aln.impg" -r "$win" -o bed -d 0 --sequence-files "$FA" -t 1 > "$O/$al/$i.bed" 2> "$O/$al/$i.err"
  done
  echo "[$(date -Is)] end $al: $(ls "$O/$al"/*.bed | wc -l) windows, $(cat "$O/$al"/*.bed | wc -l) rows"
done
