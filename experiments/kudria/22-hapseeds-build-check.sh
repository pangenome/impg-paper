#!/usr/bin/env bash
# Build checks of the --fastga-haplotype-seeds chain on lambda01, run after 21-hapseeds-option.sh (waits for $W/opt.done).
#   sweepga v2 = 4f8ebd1 + "--fastga-haplotype-seeds" also in the batch and AGC paths, with fastga-rs from $W/fastga-rs (built by 21).
#   fastga-rs: cargo clippy -D warnings and cargo test, as its CI. sweepga: cargo test --lib, as its CI. impg-C2 = impg-C on sweepga v2: clippy --all-targets.
#   Batch path: impg-C2 align --batch-bytes 1 on chrV of S288C#0, CR85#0, ABA#0, with and without the option: FastGA calls must carry -H only with it.
# Output: $W/check/, $W/check.done at the end.
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/fastga-ctx/opt
I=/mnt/nvme3n1/guarracino/impg-paper/yeast235/input
C=$W/check
J=16
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
until [ -f $W/opt.done ]; do kill -0 $(cat $W/../opt.pid) || { log "21-hapseeds-option.sh exited without opt.done"; exit 1; }; sleep 30; done
rm -rf $C; mkdir -p $C/tmp; export TMPDIR=$C/tmp
GIT="git -c user.name=AndreaGuarracino -c user.email=AndreaGuarracino@users.noreply.github.com"
log "fastga-rs clippy and test, $(git -C $W/fastga-rs log --oneline -1)"
(cd $W/fastga-rs && CARGO_TARGET_DIR=$C/fgrs-target cargo clippy -j $J -- -D warnings > $C/fgrs-clippy.log 2>&1)
(cd $W/fastga-rs && CARGO_TARGET_DIR=$C/fgrs-target cargo test -j $J --release -- --test-threads=1 > $C/fgrs-test.log 2>&1)
grep -a "test result" $C/fgrs-test.log
git clone -q https://github.com/pangenome/sweepga $C/sweepga
git -C $C/sweepga checkout -q -b feat/fastga-haplotype-seeds 4f8ebd14b1199a35fe4e5cc6a302b1b5467eae44
$GIT -C $C/sweepga am -q $W/sweepga-v2.patch
printf '\n[patch."https://github.com/pangenome/fastga-rs"]\nfastga-rs = { path = "%s" }\n' $W/fastga-rs >> $C/sweepga/Cargo.toml
log "sweepga build and lib tests, $(git -C $C/sweepga log --oneline -1)"
(cd $C/sweepga && XDG_CACHE_HOME=$C/sweepga/.xdg-cache cargo build -j $J --release > $C/sweepga-build.log 2>&1)
$C/sweepga/target/release/sweepga --help | grep -A3 -- --fastga-haplotype-seeds
(cd $C/sweepga && XDG_CACHE_HOME=$C/sweepga/.xdg-cache cargo test -j $J --release --lib -- --test-threads=1 > $C/sweepga-test.log 2>&1)
grep -a "test result" $C/sweepga-test.log
git clone -q $W/impg-C $C/impg-C2
git -C $C/impg-C2 submodule update --init --recursive
git -C $C/impg-C2 log --oneline -1
printf '\n[patch."https://github.com/pangenome/fastga-rs"]\nfastga-rs = { path = "%s" }\n[patch."https://github.com/pangenome/sweepga"]\nsweepga = { path = "%s" }\n' $W/fastga-rs $C/sweepga >> $C/impg-C2/Cargo.toml
log "impg-C2 build and clippy"
(cd $C/impg-C2 && XDG_CACHE_HOME=$C/impg-C2/.xdg-cache cargo build -j $J --release > $C/impg-build.log 2>&1)
(cd $C/impg-C2 && XDG_CACHE_HOME=$C/impg-C2/.xdg-cache cargo clippy -j $J --release --all-targets > $C/impg-clippy.log 2>&1)
grep -ac "^warning\|^error" $C/impg-clippy.log || log "impg clippy: no warning or error lines"
samtools faidx $I/yeast11.fa S288C#0#chrV CR85#0#chrV ABA#0#chrV > $C/chrV3.fa
samtools faidx $C/chrV3.fa
for m in off on; do o=$C/batch_$m; mkdir -p $o/tmp; [ $m = on ] && opt=--fastga-haplotype-seeds || opt=
  log "start batch_$m"
  $C/impg-C2/target/release/impg align --sequence-files $C/chrV3.fa --format paf --aligner fastga --sparsify none --batch-bytes 1 -o $o/aln --temp-dir $o/tmp -t 16 -v 2 $opt > $o/log 2>&1
  log "end batch_$m: $(wc -l < $o/aln/alignments.paf) records, FastGA calls $(grep -ac 'Calling FastGA' $o/log), with -H $(grep -a 'Calling FastGA' $o/log | grep -c ' -H ' || test $? -eq 1)"
  grep -a -m2 'Calling FastGA' $o/log | sed 's#/mnt[^ ]*/##g'
done
python3 -I $W/../scripts/13-loss-all.py $C/batch-frac.tsv off=$C/batch_off/aln/alignments.paf on=$C/batch_on/aln/alignments.paf
cat $C/batch-frac.tsv
touch $W/check.done
log done
