#!/bin/bash
# Run the standalone seqwish CLI with the parameters impg graph passes to seqwish (-k 23, -B 10000000, in memory).
# chrIV inputs: chrIV.fa (zcat of chrIV.fa.gz) and the filtered PAF that the hung impg run wrote (octopus02 .tmpDs55ll.paf, 14406 records).
# Usage: run-seqwish.sh <seqwish binary> <fasta> <paf> <threads> <out dir> <timeout seconds>
set -euxo pipefail
BIN=$1; FA=$2; PAF=$3; T=$4; OUT=$5; LIMIT=$6
mkdir -p "$OUT"; cd "$OUT"
echo "$(date '+%F %T %Z') start bin=$BIN ($(md5sum < "$BIN" | cut -c1-12)) fa=$FA paf=$PAF threads=$T limit=${LIMIT}s host=$(hostname)"
S=$(date +%s.%N)
rc=0
timeout "$LIMIT" "$BIN" -s "$FA" -p "$PAF" -g seqwish.gfa -k 23 -B 10000000 -M -P -t "$T" -b "$OUT" > seqwish.log 2>&1 || rc=$?
E=$(date +%s.%N)
md5=NA; [ "$rc" -eq 0 ] && md5=$(md5sum < seqwish.gfa | cut -d' ' -f1)
printf "threads\texit\twall_s\tgfa_md5\n%s\t%s\t%.1f\t%s\n" "$T" "$rc" "$(echo "$E - $S" | bc)" "$md5" | tee result.tsv
echo "$(date '+%F %T %Z') end exit=$rc (124 = killed by the ${LIMIT}s limit)"
