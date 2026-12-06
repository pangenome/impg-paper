#!/usr/bin/env bash
# Step 2: alignment with impg align. Usage: 02-align.sh FASTA LABEL ALIGNER SPARSIFY FORMAT
# ALIGNER: fastga | wfmash   SPARSIFY: none | giant:0.99 | tree:5:2:0.05 (wfmash only)   FORMAT: paf | 1aln | tpa (same alignments in every format)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
fa=$1; label=$2; al=$3; sp=$4; fmt=$5
out=$ROOT/align/$label/$al/${sp//:/_}/$fmt
mkdir -p "$out" "$ROOT/tmp"
log "align input=$fa aligner=$al sparsify=$sp format=$fmt threads=$THREADS out=$out"
"$HERE/prof.sh" align "$out" "$IMPG" align --sequence-files "$fa" --format "$fmt" --aligner "$al" \
  --sparsify "$sp" -o "$out/aln" --temp-dir "$ROOT/tmp" -t "$THREADS" -v 2
find "$out/aln" -type f -printf '%s\t%p\n' | sort -k2 | tee "$out/files.tsv"
log "files: $(wc -l < "$out/files.tsv"), bytes: $(awk '{s+=$1} END{print s}' "$out/files.tsv")"
