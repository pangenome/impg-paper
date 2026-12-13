#!/usr/bin/env bash
# One timed vcfwave -p 0,19,39,3,39,3 run: wall time, peak memory, output records, bytes and md5 (ORIGIN/ID-free md5 too).
# Usage: 12-vcfwave-run.sh LABEL VCFWAVE THREADS IN.vcf OUTDIR   (on octopus); appends a row to OUTDIR/runs.tsv
set -euxo pipefail
export TZ=MST7
L=$1; V=$2; T=$3; IN=$(readlink -f "$4"); O=$5; mkdir -p "$O"; cd "$O"
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start $L: vcfwave $V (md5 $(md5sum < "$V" | cut -c1-12)), threads $T, input $IN ($(grep -vc '^#' "$IN") records)"
$TIME -f '%e\t%M' -o $L.time "$V" -t $T --quiet -p 0,19,39,3,39,3 "$IN" > $L.vcf 2> $L.log
row="$L\t$T\t$(cat $L.time)\t$(grep -vc '^#' $L.vcf)\t$(stat -c %s $L.vcf)\t$(grep -v '^#' $L.vcf | md5sum | cut -c1-12)\t$(grep -v '^#' $L.vcf | cut -f1,2,4-7,9- | md5sum | cut -c1-12)"
echo -e "$row" | tee -a runs.tsv
log "end $L"
