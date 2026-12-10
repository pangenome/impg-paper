#!/usr/bin/env bash
# Filter a raw (impg align --no-filter) PAF with the sweepga CLI at the commit impg pins (c512e41), with impg align's defaults
# (--num-mappings many:many) unless ARGS override them. Usage: 06-filter-cli.sh RAW_LABEL LABEL [sweepga ARGS...]
# Output: $W/align/LABEL/aln/alignments.paf, profile in $W/align/LABEL/prof/, stats in $W/align/LABEL/stats.tsv
set -euxo pipefail
W=/tmp/impg-paper/sweepga-filter
SG=$W/sweepga-c512e41/target/release/sweepga
raw=$1; label=$2; shift 2
out=$W/align/$label
export XDG_CACHE_HOME=$W/xdg-cache   # the sweepga/FastGA/wfmash binaries of this build, not the shared ~/.cache/sweepga
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
rm -rf "$out"; mkdir -p "$out/aln"
log "cli filter raw=$raw label=$label extra=[$*] sweepga=$($SG --version) commit=$(git -C $W/sweepga-c512e41 rev-parse --short HEAD)"
nm=(--num-mappings many:many)   # impg align's default; sweepga's own is 1:many
if [[ " $* " == *" --num-mappings "* ]]; then nm=(); fi
$W/scripts/prof.sh filter "$out" "$SG" "$W/align/$raw/aln/alignments.paf" "${nm[@]}" --output-file "$out/aln/alignments.paf" -t 32 "$@"
awk -F'\t' -v l="$label" '{n++; q+=$4-$3; m+=$10} END{print "label\trecords\tquery_aligned_bp\tmatches\n" l"\t"n+0"\t"q+0"\t"m+0}' "$out/aln/alignments.paf" | tee "$out/stats.tsv"
log "done $label"
