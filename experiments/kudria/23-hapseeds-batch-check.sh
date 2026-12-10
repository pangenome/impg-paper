#!/usr/bin/env bash
# Batch path of --fastga-haplotype-seeds on lambda01, after 22-hapseeds-build-check.sh showed that sweepga's batch FastGA call (align_direct_paf) ignored the option.
#   sweepga v3 = 4f8ebd1 + "--fastga-haplotype-seeds", now also passing -H (and one genome argument for a batch against itself) in align_direct_paf.
#   impg-C3 = impg-C on sweepga v3 and fastga-rs from 21. sweepga lib tests; impg align on chrV of S288C#0, CR85#0, ABA#0:
#   --batch-bytes 1 without and with the option, and one FastGA run with the option. FastGA argv is read from /proc while each runs.
# Output: $W/check3/, $W/check3.done at the end.
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/fastga-ctx/opt
C=$W/check3
J=16
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
rm -rf $C; mkdir -p $C/tmp; export TMPDIR=$C/tmp
GIT="git -c user.name=AndreaGuarracino -c user.email=AndreaGuarracino@users.noreply.github.com"
git clone -q https://github.com/pangenome/sweepga $C/sweepga
git -C $C/sweepga checkout -q -b feat/fastga-haplotype-seeds 4f8ebd14b1199a35fe4e5cc6a302b1b5467eae44
$GIT -C $C/sweepga am -q $W/sweepga-v3.patch
printf '\n[patch."https://github.com/pangenome/fastga-rs"]\nfastga-rs = { path = "%s" }\n' $W/fastga-rs >> $C/sweepga/Cargo.toml
log "sweepga lib tests, $(git -C $C/sweepga log --oneline -1)"
(cd $C/sweepga && XDG_CACHE_HOME=$C/sweepga/.xdg-cache cargo test -j $J --release --lib -- --test-threads=1 > $C/sweepga-test.log 2>&1)
grep -a "test result" $C/sweepga-test.log
git clone -q $W/impg-C $C/impg-C3
git -C $C/impg-C3 submodule update --init --recursive
printf '\n[patch."https://github.com/pangenome/fastga-rs"]\nfastga-rs = { path = "%s" }\n[patch."https://github.com/pangenome/sweepga"]\nsweepga = { path = "%s" }\n' $W/fastga-rs $C/sweepga >> $C/impg-C3/Cargo.toml
log "impg-C3 build, $(git -C $C/impg-C3 log --oneline -1)"
(cd $C/impg-C3 && XDG_CACHE_HOME=$C/impg-C3/.xdg-cache cargo build -j $J --release > $C/impg-build.log 2>&1)
F=$W/check/chrV3.fa
for run in "batch_off --batch-bytes 1" "batch_on --batch-bytes 1 --fastga-haplotype-seeds" "single_on --fastga-haplotype-seeds" "single_off"; do set -- $run; n=$1; shift; o=$C/$n; mkdir -p $o/tmp
  log "start $n: options $*"
  $C/impg-C3/target/release/impg align --sequence-files $F --format paf --aligner fastga --sparsify none -o $o/aln --temp-dir $o/tmp -t 16 -v 2 "$@" > $o/log 2>&1 &
  p=$!
  while kill -0 $p 2>/dev/null; do for q in $(ps -u $(id -u) -o pid=,comm= | awk '$2=="FastGA"{print $1}'); do tr '\0' ' ' < /proc/$q/cmdline 2>/dev/null | sed "s#$C/##g" >> $o/fastga-argv.txt && echo >> $o/fastga-argv.txt; done; sleep 0.2; done
  wait $p
  sort -u $o/fastga-argv.txt -o $o/fastga-argv.txt
  log "end $n: $(wc -l < $o/aln/alignments.paf) records, md5 $(md5sum < $o/aln/alignments.paf | cut -c1-32), CR85-S288C records $(awk '($1~/S288C/&&$6~/CR85/)||($1~/CR85/&&$6~/S288C/)' $o/aln/alignments.paf | wc -l), distinct FastGA argv: $(wc -l < $o/fastga-argv.txt)"
  cat $o/fastga-argv.txt
done
touch $W/check3.done
log done
