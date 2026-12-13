#!/usr/bin/env bash
# vcfwave -p 0,19,39,3,39,3 -t 1 on one VCF record, under a memory cap (ulimit -v) and a time limit; the output is only
# counted (records, bytes), not kept; peak RSS from GNU time, also for runs that the cap or the limit stops.
# Usage: 14-record-mem.sh IN.vcf POS CAP_GB LIMIT_MIN OUTDIR   (VCFWAVE=path); appends a row to OUTDIR/records.tsv
set -euxo pipefail
export TZ=MST7
IN=$(readlink -f "$1"); P=$2; CAP=$3; LIM=$4; O=$5; mkdir -p "$O"; cd "$O"
VCFWAVE=${VCFWAVE:-/scratch/guarracino/tmp/impg-paper/indels/bin/vcflib-b6f022c/build/vcfwave}
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
{ grep '^#' "$IN"; grep -v '^#' "$IN" | awk -v p=$P '$2 == p'; } > rec.$P.vcf
read -r nalt maxlen < <(grep -v '^#' rec.$P.vcf | awk '{n = split($5, a, ","); m = length($4); for (i = 1; i <= n; i++) if (length(a[i]) > m) m = length(a[i]); print n, m}')
log "start record $P: $nalt ALT, longest allele $maxlen bp, INFO $(grep -v '^#' rec.$P.vcf | cut -f8 | wc -c) bytes, cap $CAP GB, limit $LIM min, $VCFWAVE on $(hostname)"
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
# time waits for timeout, which waits for vcfwave, so %M is the peak RSS of vcfwave also when timeout or the cap stops it
( ulimit -v $((CAP * 1024 * 1024)); exec $TIME -f '%e\t%M\t%x' -o time.$P.txt timeout ${LIM}m "$VCFWAVE" -t 1 --quiet -p 0,19,39,3,39,3 rec.$P.vcf ) 2> wave.$P.log \
  | awk '!/^#/ {n++} {b += length($0) + 1} END {print n + 0, b + 0}' > out.$P.txt || log "vcfwave pipeline exit $?, classified below"
read -r wall peak code < <(tail -1 time.$P.txt)   # GNU time writes a status line first when the exit code is not 0
status=done; [ "$code" = 124 ] && status=timeout; grep -q 'bad_alloc' wave.$P.log && status=memory_cap
[ $status != done ] || [ "$code" = 0 ] || { log "vcfwave exit $code without timeout or bad_alloc, see wave.$P.log"; exit 1; }
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $P $nalt $maxlen $status $wall $peak "$(cat out.$P.txt | tr ' ' '\t')" "$(hostname)" | tee -a records.tsv
log "end record $P: $status, $wall s, peak RSS $peak kB, output records and bytes $(cat out.$P.txt)"
