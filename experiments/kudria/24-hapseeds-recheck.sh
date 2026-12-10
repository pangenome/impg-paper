#!/usr/bin/env bash
# Recheck on lambda01, before the impg PR: impg main 4c02c5c (M) vs impg main + "align: --fastga-haplotype-seeds" on sweepga PR #66 head (P).
#   Default yeast11 must stay byte-identical (0c18dc1 gave md5 c8ba66d3; main 4c02c5c writes kept records in coordinate order, so M is the reference).
#   With --fastga-haplotype-seeds, the default -f is now 10 per haplotype: FastGA call, fractions, time.
# Output: $W/, $W/recheck.done at the end.
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/fastga-ctx/recheck
I=/mnt/nvme3n1/guarracino/impg-paper/yeast235/input
S=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/fastga-ctx/scripts
PROF=/mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/prof.sh
SWEEPGA_SHA=$1
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
rm -rf $W; mkdir -p $W/tmp; export TMPDIR=$W/tmp
for v in M P; do
  git clone -q https://github.com/pangenome/impg $W/impg-$v
  git -C $W/impg-$v checkout -q --detach 4c02c5c8f22955877d0f81b3b6e2527be9507429
done
git -C $W/impg-P -c user.name=AndreaGuarracino -c user.email=andreaguarracino@outlook.com am -q $W/../recheck-impg.patch
sed -i "s|^sweepga = { git = \"https://github.com/pangenome/sweepga\", rev = \"[0-9a-f]*\"|sweepga = { git = \"https://github.com/pangenome/sweepga\", rev = \"$SWEEPGA_SHA\"|" $W/impg-P/Cargo.toml
sed -i "s|^fastga-rs = { git = \"https://github.com/pangenome/fastga-rs\", rev = \"[0-9a-f]*\"|fastga-rs = { git = \"https://github.com/pangenome/fastga-rs\", rev = \"601d85bcb2aaf543d23237247e82bdc63a1caa4e\"|" $W/impg-P/Cargo.toml
grep -n '^sweepga = \|^fastga-rs = ' $W/impg-P/Cargo.toml
for v in M P; do
  git -C $W/impg-$v submodule update --init --recursive
  (cd $W/impg-$v && XDG_CACHE_HOME=$W/impg-$v/.xdg-cache cargo build -j 32 --release > $W/build-$v.log 2>&1)
  log "built impg-$v: $(git -C $W/impg-$v log --oneline -1)"
done
grep -A2 'name = "sweepga"\|name = "fastga-rs"' $W/impg-P/Cargo.lock
$W/impg-P/target/release/impg align --help | grep -A6 -- --fastga-haplotype-seeds
run() { local n=$1 v=$2; shift 2; local o=$W/$n; mkdir -p $o/tmp; log "start $n: impg-$v, extra options: $*; load $(cut -d' ' -f1-3 /proc/loadavg)"
  XDG_CACHE_HOME=$o/.xdg-cache TMPDIR=$o/tmp $PROF align $o $W/impg-$v/target/release/impg align --sequence-files $I/yeast11.fa --format paf --aligner fastga --sparsify none -o $o/aln --temp-dir $o/tmp -t 32 -v 2 "$@"
  log "end $n: $(wc -l < $o/aln/alignments.paf) records, md5 $(md5sum < $o/aln/alignments.paf | cut -c1-32); $(tail -1 $o/prof/align.summary.tsv)"
  grep -a -m1 'Calling FastGA' $o/prof/align.log | sed 's#/mnt[^ ]*/##g'; rm -rf $o/tmp; }
run y11_M M
run y11_P P
run y11_PH P --fastga-haplotype-seeds
if cmp $W/y11_M/aln/alignments.paf $W/y11_P/aln/alignments.paf; then log "y11_M vs y11_P: PAF byte-identical"; else log "y11_M vs y11_P: PAF DIFFERS"; fi
python3 -I $S/13-loss-all.py $W/frac.tsv M=$W/y11_M/aln/alignments.paf PH=$W/y11_PH/aln/alignments.paf
cut -f1,3,7 $W/frac.tsv
touch $W/recheck.done
log done
