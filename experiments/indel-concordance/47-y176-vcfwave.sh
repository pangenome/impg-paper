#!/usr/bin/env bash
# Step 06 vcfwave on the y176 chrV impg VCF (13-y176-chrV.sh, impg 9d150ec) with vcflib b118a9b and b6f022c, one run after
# the other on one host, -t 24 -p 0,19,39,3,39,3 as 01-normalize.sh. Two inputs: LV=0 records (STRICT_POP=lv0, the
# 06-graph.sh default) and vcfbub -l 0 -a 10000 (STRICT_POP=vcfbub, Fig. 3d). Each run under a memory cap (ulimit -v) and a
# time limit; the output is not kept, only counted (records, bytes, md5 of CHROM POS REF ALT GT sorted).
# Usage: 47-y176-vcfwave.sh IMPG.vcf OUT OLD_VCFWAVE NEW_VCFWAVE CAP_GB LIMIT_MIN   (on octopus07); rows in OUT/runs.tsv
set -euxo pipefail
export TZ=CET-1
IN=$(readlink -f "$1"); O=$2; OLD=$3; NEW=$4; CAP=$5; LIM=$6; T=24; mkdir -p "$O"; cd "$O"
export PATH=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time; VCFBUB=/moosefs/guarracino/git/vcfbub/target/release/vcfbub
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start 47-y176-vcfwave: host $(hostname), input $IN (md5 $(md5sum < "$IN" | cut -c1-12), $(grep -vc '^#' "$IN") records), old $OLD (md5 $(md5sum < "$OLD" | cut -c1-12)), new $NEW (md5 $(md5sum < "$NEW" | cut -c1-12)), -t $T, cap $CAP GB, limit $LIM min"
bcftools view -i 'INFO/LV=0' "$IN" -Ov -o lv0.vcf
"$VCFBUB" -l 0 -a 10000 -i "$IN" > vcfbub.vcf
for i in lv0 vcfbub; do
  log "$i input: $(grep -vc '^#' $i.vcf) records, longest allele $(grep -v '^#' $i.vcf | awk '{m = length($4); n = split($5, a, ","); for (j = 1; j <= n; j++) if (length(a[j]) > m) m = length(a[j]); if (m > x) x = m} END {print x + 0}') bp, most ALTs $(grep -v '^#' $i.vcf | awk '{n = split($5, a, ","); if (n > x) x = n} END {print x + 0}')"
done
[ -s runs.tsv ] || printf 'input\tvcflib\tthreads\tstatus\twall_s\tpeak_rss_kb\trecords\tbytes\tmd5_calls\thost\n' > runs.tsv
for i in lv0 vcfbub; do for l in b118a9b:$OLD b6f022c:$NEW; do
  L=${l%%:*}; V=${l#*:}; log "start $i $L"
  # time waits for timeout, which waits for vcfwave, so %M is the peak RSS of vcfwave also when the cap or the limit stops it
  ( ulimit -v $((CAP * 1024 * 1024)); exec $TIME -f '%e\t%M\t%x' -o $i.$L.time timeout ${LIM}m "$V" -t $T --quiet -p 0,19,39,3,39,3 $i.vcf ) 2> $i.$L.log \
    | tee >(awk '!/^#/ {n++} {b += length($0) + 1} END {print n + 0, b + 0}' > $i.$L.count) \
    | grep -v '^#' | cut -f1,2,4,5,10- | sort -S 8G -T "$O" | md5sum | cut -c1-12 > $i.$L.md5 || log "$i $L pipeline exit $?, classified below"
  sleep 2   # the awk of the process substitution may still be writing
  read -r wall peak code < <(tail -1 $i.$L.time)
  status=done; [ "$code" = 124 ] && status=timeout; grep -q 'bad_alloc' $i.$L.log && status=memory_cap
  [ $status != done ] || [ "$code" = 0 ] || { log "$i $L: vcfwave exit $code without timeout or bad_alloc, see $O/$i.$L.log"; exit 1; }
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $i $L $T $status $wall $peak "$(tr ' ' '\t' < $i.$L.count)" "$(cat $i.$L.md5)" "$(hostname)" | tee -a runs.tsv
  log "end $i $L: $status, $wall s, peak RSS $peak kB"
done; done
log "end 47-y176-vcfwave"
