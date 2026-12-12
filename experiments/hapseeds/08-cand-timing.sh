#!/usr/bin/env bash
# Replicate timing of impg align for the closest candidates: 3 rounds, each round the configurations in a rotated order on
# the pinned CPUs; PAF md5 against the first run. Usage: 08-cand-timing.sh NAME...   (on lambda01; NAME in CONFIGS or CANDS)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
T=$W/cand_timing.tsv; C=("$@"); k=${#C[@]}
for rep in 1 2 3; do
  for i in $(seq 0 $((k - 1))); do
    cfg=${C[$(( (i + rep - 1) % k ))]}; O=$W/cand_timing/$cfg.$rep; rm -rf "$O"; mkdir -p "$O"
    flags=$(flags_of "$cfg" 2> /dev/null || cand_flags "$cfg"); ref=$W/$cfg; [ -d "$ref" ] || ref=$W/cand/$cfg
    run "$T" "$cfg.align.$rep" "$IMPG" align --sequence-files "$FA" --format paf --aligner fastga --sparsify none -o "$O/aln" \
      --temp-dir "$W/tmp" -t "$THREADS" -v 2 $flags > "$O/align.log" 2>&1
    a=$(md5sum < "$O/aln/alignments.paf" | cut -c1-32); b=$(md5sum < "$ref/aln/alignments.paf" | cut -c1-32)
    log "$cfg rep $rep: PAF md5 $a, first run $b, $([ "$a" = "$b" ] && echo same || echo DIFFERENT)"
    rm -rf "$O/aln"
  done
done
log "candidate timing done"
