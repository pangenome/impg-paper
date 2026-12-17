#!/usr/bin/env bash
# impg gfa2vcf on yeast12 control: origin/main (povu b9ac5d6) vs PR deps/povu-b7e7f06-ngaps (povu b7e7f06), flag off and on.
# Usage: 06-impg-bump.sh   (on lambda01; needs $P/impg-main and $P/impg-pr source trees); done-file runs/impg-bump/done
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh   # htslib/jemalloc build env
P=/scratch/guarracino/tmp/impg-paper/povu-lv0; G=/scratch/guarracino/tmp/impg-paper/y176-hubs; O=$P/runs/impg-bump; REF='S288C#0#chrV'
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $O; rm -f $O/done $O/summary.tsv; log "start 06-impg-bump"
for v in main pr; do
  log "build impg-$v"
  (cd $P/impg-$v && CARGO_TARGET_DIR=$P/target-impg-$v XDG_CACHE_HOME=$P/cache taskset -c 0-31 cargo build --release -j 32)
done
lv0() { grep -v '^#' "$1" | awk -F'\t' '{n++} $8 ~ /(^|;)LV=0(;|$)/ {z++; l = length($4); if (l > m) {m = l; p = $2}}
  END {printf "%d records\t%d LV=0\tlongest LV=0 REF %d bp at POS %d", n, z, m, p}'; }
for g in yeast12/control y176/control; do
  n=${g/\//-}; D=$G/${g%%/*}/fix-graphs/${g#*/}
  for v in main:main:'' pr:off:'' pr:on:--n-gaps-as-missing; do
    b=${v%%:*}; r=${v#*:}; t=${r%%:*}; f=${r#*:}
    log "$n $t"
    $TIME -f '%e\t%M' -o $O/$n.$t.time taskset -c 0-31 $P/target-impg-$b/release/impg gfa2vcf -g $D/impg.gfa -r "$REF" $f -o $O/$n.$t.vcf
    echo -e "$n\t$t\t$(cut -f1 $O/$n.$t.time) s\t$(cut -f2 $O/$n.$t.time) kB\t$(lv0 $O/$n.$t.vcf)" >> $O/summary.tsv
  done
  # record diff without LV/PS (they change when a site splits), as in Result 5
  strip() { grep -v '^#' "$1" | awk -F'\t' -v OFS='\t' '{gsub(/(^|;)(LV|PS)=[^;]*/, "", $8); print}' | sort; }
  comm -3 <(strip $O/$n.main.vcf) <(strip $O/$n.off.vcf) | awk -F'\t' -v n=$n '$1 != "" {a++} $1 == "" {b++} END {printf "%s\tmain-only %d\toff-only %d (records without LV/PS)\n", n, a, b}' >> $O/summary.tsv
  cmp -s <(grep -v '^##' $O/$n.off.vcf) <(grep -v '^##' $P/runs/ngaps-test/$n.off.vcf) && echo -e "$n\toff identical to povu-lv0 driver off (body)" >> $O/summary.tsv || echo -e "$n\toff DIFFERS from driver off" >> $O/summary.tsv
  cmp -s <(grep -v '^##' $O/$n.on.vcf) <(grep -v '^##' $P/runs/ngaps-test/$n.on.vcf) && echo -e "$n\ton identical to povu-lv0 driver on (body)" >> $O/summary.tsv || echo -e "$n\ton DIFFERS from driver on" >> $O/summary.tsv
done
cat $O/summary.tsv >&2; log "end 06-impg-bump"; touch $O/done
