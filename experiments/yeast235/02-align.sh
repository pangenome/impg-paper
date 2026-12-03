#!/usr/bin/env bash
# Step 2: alignment with impg align (FastGA). Usage: 02-align.sh FASTA LABEL SPARSIFY FORMAT
# SPARSIFY: none | giant:0.99 | tree:5:2:0.05     FORMAT: paf | 1aln
set -euxo pipefail
source "$(dirname "$0")/config.sh"
fa=$1; label=$2; sp=$3; fmt=$4
out=$ROOT/align/$label/${sp//:/_}/$fmt
mkdir -p "$out" "$ROOT/tmp"
log "align input=$fa sparsify=$sp format=$fmt threads=$THREADS out=$out"
"$HERE/prof.sh" align "$out" "$IMPG" align --sequence-files "$fa" --format "$fmt" \
  --sparsify "$sp" -o "$out/aln" --temp-dir "$ROOT/tmp" -t "$THREADS" -v 2
find "$out/aln" -type f -printf '%s\t%p\n' | sort -k2 | tee "$out/files.tsv"
log "files: $(wc -l < "$out/files.tsv"), bytes: $(awk '{s+=$1} END{print s}' "$out/files.tsv")"
