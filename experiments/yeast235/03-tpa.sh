#!/usr/bin/env bash
# Step 3: PAF (cg:Z CIGAR) -> TPA with cigzip compress (standard tracepoints, defaults).
# Usage: 03-tpa.sh LABEL ALIGNER SPARSIFY   (reads the PAF made by 02-align.sh)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
label=$1; al=$2; sp=$3
in=$ROOT/align/$label/$al/${sp//:/_}/paf/aln
out=$ROOT/align/$label/$al/${sp//:/_}/tpa
mkdir -p "$out/aln"
mapfile -t pafs < <(find "$in" -name '*.paf' | sort)
[ "${#pafs[@]}" -gt 0 ] || { log "no PAF in $in"; exit 1; }
log "tpa: ${#pafs[@]} PAF files from $in"
printf '%s\n' "${pafs[@]}" > "$out/inputs.txt"
"$HERE/prof.sh" tpa "$out" bash -c 'set -euo pipefail; while read -r p; do "$0" compress -i "$p" -o "$1/aln/$(basename "${p%.paf}").tpa"; done < "$2"' "$CIGZIP" "$out" "$out/inputs.txt"
find "$out/aln" -type f -printf '%s\t%p\n' | sort -k2 | tee "$out/files.tsv"
log "files: $(wc -l < "$out/files.tsv"), bytes: $(awk '{s+=$1} END{print s}' "$out/files.tsv")"
