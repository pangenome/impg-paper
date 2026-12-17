#!/usr/bin/env bash
# povu-vcf (driver/) on povu-pr38 (b7e7f06) and povu-topo (sites from cycle equivalence), and vg deconstruct 1.72.0 -a, on
# yeast12 and y176 control; then site boundaries shared with vg (07-compare.py).
# Usage: 07-topo-test.sh [TAG]   (on lambda01; needs $P/povu-pr38 and $P/povu-topo); writes runs/topo-test[-TAG]/, done-file done
set -euxo pipefail
P=/scratch/guarracino/tmp/impg-paper/povu-lv0; G=/scratch/guarracino/tmp/impg-paper/y176-hubs; O=$P/runs/topo-test${1:+-$1}; REF='S288C#0#chrV'
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time; VG=/gnu/store/vng7jnkcf3vyf9dz0ig4njpwbb13b024-vg-1.72.0/bin/vg
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $O; rm -f $O/done $O/summary.tsv; log "start 07-topo-test $O"
for v in pr38 topo; do
  d=$P/driver-$v; mkdir -p $d/src; cp $P/src/driver/src/main.rs $d/src/
  printf '[package]\nname = "povu-vcf"\nversion = "0.1.0"\nedition = "2021"\n[dependencies]\npovu = { package = "povu-rs", path = "%s/povu-%s/povu-rs", default-features = false }\n' $P $v > $d/Cargo.toml
  (cd $d && CARGO_TARGET_DIR=$P/target-driver-$v XDG_CACHE_HOME=$P/cache taskset -c 0-31 ~/.cargo/bin/cargo build --release)
done
stats() { grep -v '^#' "$1" | awk -F'\t' '{n++; l = length($4); if (l > a) a = l} $8 ~ /(^|;)LV=0(;|$)/ {z++; if (l > m) {m = l; p = $2}}
  END {printf "%d records\t%d LV=0\tlongest LV=0 REF %d bp at POS %d\tlongest REF any level %d bp", n, z, m, p, a}'; }
for g in yeast12/control y176/control; do
  n=${g/\//-}; D=$G/${g%%/*}/fix-graphs/${g#*/}
  for v in pr38 topo; do
    log "$n $v"
    $TIME -f '%e\t%M' -o $O/$n.$v.time taskset -c 0-31 $P/target-driver-$v/release/povu-vcf $D/impg.gfa "$REF" > $O/$n.$v.vcf
    echo -e "$n\t$v\t$(cut -f1 $O/$n.$v.time) s\t$(cut -f2 $O/$n.$v.time) kB\t$(stats $O/$n.$v.vcf)" >> $O/summary.tsv
  done
  if [ ! -s $P/runs/vg/$n.vcf ]; then   # vg once per graph: the reference renamed so vg loads it as a reference path
    mkdir -p $P/runs/vg; log "$n vg"
    sed "s/^P\t$REF\t/P\tS288C_chrV\t/" $D/impg.gfa > $P/runs/vg/$n.ref.gfa
    $TIME -f '%e\t%M' -o $P/runs/vg/$n.time taskset -c 0-31 $VG deconstruct -p S288C_chrV -a -t 32 $P/runs/vg/$n.ref.gfa > $P/runs/vg/$n.vcf
    rm $P/runs/vg/$n.ref.gfa
  fi
  echo -e "$n\tvg\t$(cut -f1 $P/runs/vg/$n.time) s\t$(cut -f2 $P/runs/vg/$n.time) kB\t$(stats $P/runs/vg/$n.vcf)" >> $O/summary.tsv
  for v in pr38 topo; do python3 $P/src/07-compare.py $O/$n.$v.vcf $P/runs/vg/$n.vcf "$n $v" >> $O/summary.tsv; done
done
cat $O/summary.tsv >&2; log "end 07-topo-test"; touch $O/done
