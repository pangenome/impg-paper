#!/usr/bin/env bash
# Usage: W=... 10-cargo-test.sh REPO BRANCH... Clone pangenome/REPO at each BRANCH under $W/REPO.BRANCH (with submodules), then
# cargo build --release and cargo test --release -- --test-threads=1. Prints the onecode and fastga pins from Cargo.lock and the
# test summary. tux hosts lack zlib headers: use the conda zlib 1.2.13 headers as 00-build.sh does.
set -euxo pipefail
REPO=$1; shift; W=${W:-/scratch/guarracino/tmp/impg-paper/onecode-rs-pr}; export PATH=$HOME/.cargo/bin:$PATH
log() { echo "[$(date '+%F %T %Z')] $*"; }
log "start 10-cargo-test $REPO on $(hostname), $(cargo --version), gcc $(gcc -dumpfullversion), load $(cut -d' ' -f1-3 /proc/loadavg)"
if [ ! -e /usr/include/zlib.h ]; then
  Z=$HOME/.conda/pkgs/zlib-1.2.13-hd590300_5; mkdir -p $W/zdev/include $W/zdev/lib
  cp $Z/include/zlib.h $Z/include/zconf.h $W/zdev/include/; ln -sf /usr/lib/x86_64-linux-gnu/libz.so.1 $W/zdev/lib/libz.so
  export C_INCLUDE_PATH=$W/zdev/include LIBRARY_PATH=$W/zdev/lib
fi
for br in "$@"; do n=$REPO.${br//\//_}; D=$W/$n; rm -rf $D
  git clone -q --recurse-submodules -b $br https://github.com/pangenome/$REPO.git $D
  log "$br: $REPO $(git -C $D rev-parse --short HEAD)"
  [ -e $D/Cargo.lock ] && grep -A2 -E '^name = "(onecode|fastga-rs)"' $D/Cargo.lock
  mkdir -p $D/tmp; cd $D; export TMPDIR=$D/tmp CARGO_TARGET_DIR=$D/target
  cargo build --release > $W/$n.build.log 2>&1
  rc=0; cargo test --release -- --test-threads=1 > $W/$n.test.log 2>&1 || rc=$?; cd $W
  log "$br: cargo test rc=$rc"; awk '/^test result:|FAILED|panicked/' $W/$n.test.log
  log "$br: tests passed $(awk '/^test result/ {p+=$4; f+=$6} END {print p", failed " f}' $W/$n.test.log)"
done
log "end 10-cargo-test"
