#!/usr/bin/env bash
# Replicate timing of the alignment step: 3 rounds, each round the 4 configurations in a rotated order, on the pinned
# CPUs, so a load change on the shared host hits every configuration. Each PAF is compared with the 01-run.sh PAF (md5).
# Usage: 02-timing.sh   (on lambda01, after run-all.sh)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
T=$W/timing.tsv; mapfile -t C < <(cut -d'|' -f1 <<< "$CONFIGS")
for rep in 1 2 3; do
  for i in 0 1 2 3; do
    cfg=${C[$(( (i + rep - 1) % 4 ))]}; O=$W/timing/$cfg.$rep; rm -rf "$O"; mkdir -p "$O"
    run "$T" "$cfg.align.$rep" "$IMPG" align --sequence-files "$FA" --format paf --aligner fastga --sparsify none -o "$O/aln" \
      --temp-dir "$W/tmp" -t "$THREADS" -v 2 $(flags_of "$cfg") > "$O/align.log" 2>&1
    a=$(md5sum < "$O/aln/alignments.paf" | cut -c1-32); b=$(md5sum < "$W/$cfg/aln/alignments.paf" | cut -c1-32)
    log "$cfg rep $rep: PAF md5 $a, 01-run.sh PAF md5 $b, $([ "$a" = "$b" ] && echo same || echo DIFFERENT)"
    rm -rf "$O/aln"
  done
done
log "timing done"
