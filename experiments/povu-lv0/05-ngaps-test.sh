#!/usr/bin/env bash
# driver/ on PR head 87bde53 (pr) and on povu-ngaps with the N-gap option off (off) and on (on); yeast12 and y176 control.
# Usage: 05-ngaps-test.sh   (on lambda01); writes runs/ngaps-test/, done-file runs/ngaps-test/done
set -euxo pipefail
P=/scratch/guarracino/tmp/impg-paper/povu-lv0; G=/scratch/guarracino/tmp/impg-paper/y176-hubs; O=$P/runs/ngaps-test; REF='S288C#0#chrV'
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $O; rm -f $O/done $O/summary.tsv; log "start 05-ngaps-test"
for v in pr:pr off:ngaps on:ngaps; do
  d=$P/driver-${v%%:*}; mkdir -p $d/src; cp $P/src/driver/src/main.rs $d/src/
  [ ${v%%:*} = on ] && sed -i 's|.expect("parse GFA");|.expect("parse GFA").with_n_gaps_as_missing(true);|' $d/src/main.rs
  printf '[package]\nname = "povu-vcf"\nversion = "0.1.0"\nedition = "2021"\n[dependencies]\npovu = { package = "povu-rs", path = "%s/povu-%s/povu-rs", default-features = false }\n' $P ${v#*:} > $d/Cargo.toml
  (cd $d && CARGO_TARGET_DIR=$P/target-driver-${v%%:*} XDG_CACHE_HOME=$P/cache taskset -c 0-31 ~/.cargo/bin/cargo build --release)
done
grep -c with_n_gaps_as_missing $P/driver-on/src/main.rs
lv0() { grep -v '^#' "$1" | awk -F'\t' '{n++} $8 ~ /(^|;)LV=0(;|$)/ {z++; l = length($4); if (l > m) {m = l; p = $2; a = split($5, x, ",")}}
  END {printf "%d records\t%d LV=0\tlongest LV=0 REF %d bp at POS %d (end %d) with %d ALT\n", n, z, m, p, p + m - 1, a}'; }
for g in yeast12/control y176/control; do
  n=${g/\//-}; D=$G/${g%%/*}/fix-graphs/${g#*/}
  for v in pr off on; do
    log "$n $v"
    $TIME -f '%e\t%M' -o $O/$n.$v.time taskset -c 0-31 $P/target-driver-$v/release/povu-vcf $D/impg.gfa "$REF" > $O/$n.$v.vcf
    echo -e "$n\t$v\t$(cut -f1 $O/$n.$v.time) s\t$(cut -f2 $O/$n.$v.time) kB\t$(lv0 $O/$n.$v.vcf)" >> $O/summary.tsv
  done
  if cmp -s $O/$n.pr.vcf $O/$n.off.vcf; then echo -e "$n\toff byte-identical to pr" >> $O/summary.tsv; else echo -e "$n\toff DIFFERS from pr" >> $O/summary.tsv; fi
done
cat $O/summary.tsv >&2; log "end 05-ngaps-test"; touch $O/done
