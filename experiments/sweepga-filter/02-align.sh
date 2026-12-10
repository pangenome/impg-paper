#!/usr/bin/env bash
# One impg align run on yeast11 (PAF, sparsify none, -t 32). Usage: 02-align.sh LABEL ALIGNER [EXTRA impg align ARGS...]
# Output: $W/align/LABEL/aln/alignments.paf, profile in $W/align/LABEL/prof/, stats in $W/align/LABEL/stats.tsv
set -euxo pipefail
W=/tmp/impg-paper/sweepga-filter
IMPG=$W/impg-2c123bf/target/release/impg
FA=$W/input/yeast11.fa
label=$1; al=$2; shift 2
out=$W/align/$label
export XDG_CACHE_HOME=$W/xdg-cache   # the sweepga/FastGA/wfmash binaries of this build, not the shared ~/.cache/sweepga
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
rm -rf "$out/aln" "$out/tmp"; mkdir -p "$out/tmp"
log "align label=$label aligner=$al extra=[$*] impg=$($IMPG --version) commit=$(git -C $W/impg-2c123bf rev-parse --short HEAD)"
$W/scripts/prof.sh align "$out" "$IMPG" align --sequence-files "$FA" --format paf --aligner "$al" --sparsify none \
  -o "$out/aln" --temp-dir "$out/tmp" -t 32 -v 2 "$@"
P=$out/aln/alignments.paf
awk -F'\t' -v l="$label" '{n++; q+=$4-$3; m+=$10} END{print "label\trecords\tquery_aligned_bp\tmatches\n" l"\t"n+0"\t"q+0"\t"m+0}' "$P" | tee "$out/stats.tsv"
awk '/filter kept|Running:|Calling FastGA|filter:|native records/' "$out/prof/align.log"
rmdir "$out/tmp"
log "done $label"
