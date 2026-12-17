#!/usr/bin/env bash
# povu-vcf (driver/) built on povu b9ac5d6 (base) and on the fix worktree (fix), run on the three graphs; base must equal
# the impg 4c9ab4f gfa2vcf VCF; LV=0 summary per VCF as y176-hubs/03-lv0.sh.
# Usage: 03-fix-test.sh   (on lambda01); writes runs/fix-test/, done-file runs/fix-test/done
set -euxo pipefail
P=/scratch/guarracino/tmp/impg-paper/povu-lv0; G=/scratch/guarracino/tmp/impg-paper/y176-hubs; O=$P/runs/fix-test; REF='S288C#0#chrV'
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $O; rm -f $O/done; log "start 03-fix-test"
for v in base fix; do
  mkdir -p $P/driver-$v/src; cp $P/src/driver/src/main.rs $P/driver-$v/src/
  printf '[package]\nname = "povu-vcf"\nversion = "0.1.0"\nedition = "2021"\n[dependencies]\npovu = { package = "povu-rs", path = "%s/povu-%s/povu-rs", default-features = false }\n' $P $v > $P/driver-$v/Cargo.toml
  (cd $P/driver-$v && CARGO_TARGET_DIR=$P/target-driver-$v XDG_CACHE_HOME=$P/cache taskset -c 0-31 ~/.cargo/bin/cargo build --release)
done
lv0() { grep -v '^#' "$1" | awk -F'\t' '{n++} $8 ~ /(^|;)LV=0(;|$)/ {z++; l = length($4); if (l > m) {m = l; p = $2; a = split($5, x, ",")}}
  END {printf "%d records\t%d LV=0\tlongest LV=0 REF %d bp at POS %d (end %d) with %d ALT\n", n, z, m, p, p + m - 1, a}'; }
for g in yeast12/control y176/control y176/repeat-max-1; do
  n=${g/\//-}; D=$G/${g%%/*}/fix-graphs/${g#*/}
  for v in base fix; do
    log "$n $v"
    $TIME -f '%e\t%M' -o $O/$n.$v.time taskset -c 0-31 $P/target-driver-$v/release/povu-vcf $D/impg.gfa "$REF" > $O/$n.$v.vcf
    echo -e "$n\t$v\t$(cut -f1 $O/$n.$v.time) s\t$(cut -f2 $O/$n.$v.time) kB\t$(lv0 $O/$n.$v.vcf)" >> $O/summary.tsv
  done
  if cmp -s <(grep -v '^##' $O/$n.base.vcf) <(grep -v '^##' $D/impg.vcf); then echo -e "$n\tbase equals impg VCF" >> $O/summary.tsv; else echo -e "$n\tbase DIFFERS from impg VCF" >> $O/summary.tsv; fi
done
cat $O/summary.tsv >&2; log "end 03-fix-test"; touch $O/done
