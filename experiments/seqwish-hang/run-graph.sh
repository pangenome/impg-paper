#!/bin/bash
# Run `impg graph` (pggb engine, POA scoring 5,4,6,2,24,1) on one yeast12 chromosome with a wall-time limit.
# Usage: run-graph.sh <impg binary> <chrIV|chrV> <threads> <out dir> <timeout seconds>
# Inputs: $ROOT/<chr>/<chr>.fa.gz and $ROOT/<chr>/aln.paf (copied from octopus02:/scratch/guarracino/tmp/impg-paper/indels/poa-scores/<chr>/in/).
# Output: <out dir>/impg.gfa, graph.log, result.tsv (exit code, wall seconds, GFA md5).
set -euxo pipefail
BIN=$1; CHR=$2; T=$3; OUT=$4; LIMIT=$5
ROOT=${ROOT:-/scratch/guarracino/tmp/impg-paper/seqwish-hang}
mkdir -p "$OUT"; cd "$OUT"
echo "$(date '+%F %T %Z') start bin=$BIN ($(md5sum < "$BIN" | cut -c1-12)) chr=$CHR threads=$T limit=${LIMIT}s host=$(hostname)"
S=$(date +%s.%N)
rc=0
timeout "$LIMIT" "$BIN" graph --sequence-files "$ROOT/$CHR/$CHR.fa.gz" -a "$ROOT/$CHR/aln.paf" \
  --gfa-engine pggb --poa-scoring 5,4,6,2,24,1 -g impg.gfa --temp-dir "$OUT" --deterministic -t "$T" > graph.log 2>&1 || rc=$?
E=$(date +%s.%N)
md5=NA; [ "$rc" -eq 0 ] && md5=$(md5sum < impg.gfa | cut -d' ' -f1)
printf "chr\tthreads\texit\twall_s\tgfa_md5\n%s\t%s\t%s\t%.1f\t%s\n" "$CHR" "$T" "$rc" "$(echo "$E - $S" | bc)" "$md5" | tee result.tsv
echo "$(date '+%F %T %Z') end exit=$rc (124 = killed by the ${LIMIT}s limit)"
