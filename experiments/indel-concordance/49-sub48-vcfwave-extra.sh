#!/usr/bin/env bash
# Two more b6f022c runs on the sub48 inputs of 47-y176-vcfwave.sh (OUT/lv0.vcf, OUT/vcfbub.vcf): -t 1, and -t 24 with
# MALLOC_ARENA_MAX=1 (one glibc arena; results/vcflib-ab/memory). Same cap, limit and counting as 47; rows appended to OUT/runs.tsv.
# Usage: 49-sub48-vcfwave-extra.sh OUT NEW_VCFWAVE CAP_GB LIMIT_MIN   (after 47 finished, same host)
set -euxo pipefail
export TZ=CET-1
O=$1; NEW=$2; CAP=$3; LIM=$4; cd "$O"
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
( while :; do echo "$(date +%T) $(cut -d' ' -f1-3 /proc/loadavg) $(free -g | awk '/Mem/ {print $3}')" >> load.extra.log; sleep 60; done ) &
SAMPLER=$!; trap 'kill $SAMPLER' EXIT
log "start 49-sub48-vcfwave-extra: host $(hostname), $NEW (md5 $(md5sum < "$NEW" | cut -c1-12)), cap $CAP GB, limit $LIM min"
for i in lv0 vcfbub; do for r in b6f022c-t1:1:0 b6f022c-arena1:24:1; do
  L=${r%%:*}; T=$(echo $r | cut -d: -f2); A=${r##*:}; log "start $i $L: -t $T, MALLOC_ARENA_MAX $([ $A = 1 ] && echo 1 || echo unset)"
  ( ulimit -v $((CAP * 1024 * 1024)); [ $A = 1 ] && export MALLOC_ARENA_MAX=1; exec $TIME -f '%e\t%M\t%x' -o $i.$L.time timeout ${LIM}m "$NEW" -t $T --quiet -p 0,19,39,3,39,3 $i.vcf ) 2> $i.$L.log \
    | tee >(awk '!/^#/ {n++} {b += length($0) + 1} END {print n + 0, b + 0}' > $i.$L.count) \
    | grep -v '^#' | cut -f1,2,4,5,10- | sort -S 8G -T "$O" | md5sum | cut -c1-12 > $i.$L.md5 || log "$i $L pipeline exit $?, classified below"
  sleep 2
  read -r wall peak code < <(tail -1 $i.$L.time)
  status=done; [ "$code" = 124 ] && status=timeout; grep -q 'bad_alloc' $i.$L.log && status=memory_cap
  [ $status != done ] || [ "$code" = 0 ] || { log "$i $L: vcfwave exit $code, see $O/$i.$L.log"; exit 1; }
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $i $L $T $status $wall $peak "$(tr ' ' '\t' < $i.$L.count)" "$(cat $i.$L.md5)" "$(hostname)" | tee -a runs.tsv
  log "end $i $L: $status, $wall s, peak RSS $peak kB"
done; done
log "end 49-sub48-vcfwave-extra"
