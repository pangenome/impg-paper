#!/usr/bin/env bash
# povu-vcf on povu-topo (b3a3588, genotypes from collinear matches) and povu-walk (genotypes from path walks), vs vg deconstruct -a
# (runs/vg, from 07-topo-test.sh): records, LV=0, time, peak RSS (3 runs, cores 0-31), sites (07-compare.py), genotypes (09-gtcompare.py).
# Usage: 09-walk-test.sh TAG V1 V2 ...  (on lambda01; needs $P/povu-<V>); writes runs/walk-test-TAG/, done-file done
set -euxo pipefail
P=/scratch/guarracino/tmp/impg-paper/povu-lv0; G=/scratch/guarracino/tmp/impg-paper/y176-hubs; T=$1; shift; O=$P/runs/walk-test-$T; REF='S288C#0#chrV'
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $O; rm -f $O/done $O/summary.tsv; log "start 09-walk-test $O versions $*"
for v in "$@"; do
  d=$P/driver-$v; mkdir -p $d/src; cp $P/src/driver/src/main.rs $d/src/
  printf '[package]\nname = "povu-vcf"\nversion = "0.1.0"\nedition = "2021"\n[dependencies]\npovu = { package = "povu-rs", path = "%s/povu-%s/povu-rs", default-features = false }\n' $P $v > $d/Cargo.toml
  (cd $d && CARGO_TARGET_DIR=$P/target-driver-$v XDG_CACHE_HOME=$P/cache taskset -c 0-31 ~/.cargo/bin/cargo build --release)
done
stats() { grep -v '^#' "$1" | awk -F'\t' '{n++; l = length($4)} $8 ~ /(^|;)LV=0(;|$)/ {z++; if (l > m) {m = l; p = $2}}
  END {printf "%d records\t%d LV=0\tlongest LV=0 REF %d bp at POS %d", n, z, m, p}'; }
for g in yeast12/control y176/control; do
  n=${g/\//-}; D=$G/${g%%/*}/fix-graphs/${g#*/}
  for v in "$@"; do
    for r in 1 2 3; do
      log "$n $v run $r; load $(cut -d' ' -f1 /proc/loadavg)"
      $TIME -f '%e\t%M' -o $O/$n.$v.time.$r taskset -c 0-31 $P/target-driver-$v/release/povu-vcf $D/impg.gfa "$REF" > $O/$n.$v.vcf
    done
    t=$(cat $O/$n.$v.time.* | sort -n | sed -n 2p); m=$(cut -f2 $O/$n.$v.time.* | sort -n | sed -n 2p)
    echo -e "$n\t$v\tmedian $(cut -f1 <<< "$t") s\tmedian $m kB\t$(stats $O/$n.$v.vcf)" >> $O/summary.tsv
    python3 $P/src/07-compare.py $O/$n.$v.vcf $P/runs/vg/$n.vcf "$n $v" >> $O/summary.tsv
    python3 $P/src/09-gtcompare.py $D/impg.gfa $O/$n.$v.vcf $P/runs/vg/$n.vcf "$n $v" >> $O/summary.tsv
    python3 $P/src/07-vgonly.py $O/$n.$v.vcf $P/runs/vg/$n.vcf $O/$n.$v.vgonly.tsv | sed "s/^/$n $v\t/" >> $O/summary.tsv
  done
  echo -e "$n\tvg\t$(cut -f1 $P/runs/vg/$n.time) s\t$(cut -f2 $P/runs/vg/$n.time) kB\t$(stats $P/runs/vg/$n.vcf)" >> $O/summary.tsv
done
cat $O/summary.tsv >&2; log "end 09-walk-test"; touch $O/done
