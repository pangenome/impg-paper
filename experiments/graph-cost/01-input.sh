#!/usr/bin/env bash
# The sequences impg aligns for REGION (same query as genotype-human/27-impg-graph-rebuild.sh), from an untimed
# `impg query -o gfa --debug-dir` run: $GC/REGION/input/combined.fa, bgzipped with .fai for PGGB.
# Usage: 01-input.sh REGION
set -euxo pipefail
S=$(cd "$(dirname "$0")" && pwd); source "$S/config.sh"; source "$S/query-args.sh" "$1"
D=$GC/$1/input; mkdir -p "$D/dbg"; cd "$D"
[ -s combined.fa.gz.fai ] && exit 0
log "start $1: input extraction"
taskset -c "$CORES" "$IMPG" query "${A[@]}" -o gfa --force-large-region -O g.gfa -t $T -v 1 --debug-dir dbg > query.log 2>&1
mv dbg/combined.fa combined.fa; rm -rf dbg g.gfa
apptainer exec -e -B "$GC" "$PGGB_SIF" bash -c 'bgzip -@ 24 combined.fa && samtools faidx combined.fa.gz'
log "$1: $(wc -l < combined.fa.gz.fai) sequences, $(awk '{s+=$2} END {print s}' combined.fa.gz.fai) bp"
