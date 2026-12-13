#!/usr/bin/env bash
# Peak memory of vcfwave -p 0,19,39,3,39,3 on the yeast12nd chrV impg LV=0 VCF (povu 330ac3b), by thread count and input
# slice, to tell whether memory follows threads (per-alignment WFA memory) or output size (records held before writing).
# Usage: 10-vcfwave-mem.sh IN.vcf OUTDIR   (on octopus02); writes OUTDIR/mem.tsv
set -euxo pipefail
export TZ=MST7
TOOLS=${TOOLS:-/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin}; export PATH=$TOOLS:$PATH
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
IN=$(readlink -f "$1"); O=$2; mkdir -p "$O"; cd "$O"
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start 10-vcfwave-mem: $IN ($(grep -vc '^#' "$IN") records), vcfwave $(command -v vcfwave)"
grep '^#' "$IN" > head.vcf
slice() { cat head.vcf; grep -v '^#' "$IN" | awk -v a=$1 -v b=$2 '$2 >= a && $2 < b'; }
printf 'slice\tthreads\trecords_in\tmax_allele_bp\twall_s\tpeak_rss_kb\trecords_out\tout_bytes\n' > mem.tsv
for s in 0:120000 120000:240000; do
  slice ${s%:*} ${s#*:} > in.$s.vcf
  n=$(grep -vc '^#' in.$s.vcf); m=$(grep -v '^#' in.$s.vcf | awk '{n = split($5, a, ","); for (i = 1; i <= n; i++) if (length(a[i]) > x) x = length(a[i]); if (length($4) > x) x = length($4)} END {print x}')
  for t in 1 8 24; do
    log "slice $s, $n records, longest allele $m bp, threads $t"
    $TIME -f '%e\t%M' -o time.$s.$t vcfwave -t $t --quiet -p 0,19,39,3,39,3 in.$s.vcf > out.$s.$t.vcf 2> wave.$s.$t.log
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $s $t $n $m "$(cat time.$s.$t)" $(grep -vc '^#' out.$s.$t.vcf) $(stat -c %s out.$s.$t.vcf) | tee -a mem.tsv
    rm out.$s.$t.vcf
  done
done
log "end 10-vcfwave-mem"
