#!/usr/bin/env bash
# Step 4: syncmer graph index with impg syng (no alignment, no sparsification). Usage: 04-syng.sh FASTA LABEL
set -euxo pipefail
source "$(dirname "$0")/config.sh"
fa=$1; label=$2
out=$ROOT/syng/$label
mkdir -p "$out"
log "syng input=$fa threads=$THREADS out=$out"
"$HERE/prof.sh" syng "$out" "$IMPG" syng -f "$fa" -o "$out/$label.syng" -t "$THREADS" -v 2
find "$out" -maxdepth 1 -type f -printf '%s\t%p\n' | sort -k2 | tee "$out/files.tsv"
