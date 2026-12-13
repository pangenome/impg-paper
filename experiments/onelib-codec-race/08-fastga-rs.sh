#!/usr/bin/env bash
# Usage: W=... 08-fastga-rs.sh BRANCH... Build and test pangenome/fastga-rs at each BRANCH (as CI does: cargo build --release,
# cargo test --release -- --test-threads=1), each in its own clone under $W/fastga-rs.BRANCH. Prints the deps/fastga pin and
# the test summary lines. tux hosts lack zlib headers: use the conda zlib 1.2.13 headers as 00-build.sh does.
set -euxo pipefail
W=${W:-/scratch/guarracino/tmp/impg-paper/onelib-pr}; export PATH=$HOME/.cargo/bin:$PATH
log() { echo "[$(date '+%F %T %Z')] $*"; }
log "start 08-fastga-rs on $(hostname), $(cargo --version), gcc $(gcc -dumpfullversion), load $(cut -d' ' -f1-3 /proc/loadavg)"
if [ ! -e /usr/include/zlib.h ]; then
  Z=$HOME/.conda/pkgs/zlib-1.2.13-hd590300_5; mkdir -p $W/zdev/include $W/zdev/lib
  cp $Z/include/zlib.h $Z/include/zconf.h $W/zdev/include/; ln -sf /usr/lib/x86_64-linux-gnu/libz.so.1 $W/zdev/lib/libz.so
  export C_INCLUDE_PATH=$W/zdev/include LIBRARY_PATH=$W/zdev/lib
fi
for br in "$@"; do D=$W/fastga-rs.${br//\//_}; rm -rf $D
  git clone -q --recurse-submodules -b $br https://github.com/pangenome/fastga-rs.git $D
  log "$br: fastga-rs $(git -C $D rev-parse --short HEAD), deps/fastga $(git -C $D submodule status deps/fastga)"
  md5sum $D/deps/fastga/ONElib.c $D/deps/fastga/ONElib.h
  T=$W/fastga-rs.${br//\//_}.test.log; mkdir -p $D/tmp; cd $D; export TMPDIR=$D/tmp
  cargo build --release > $W/fastga-rs.${br//\//_}.build.log 2>&1
  rc=0; cargo test --release -- --test-threads=1 > $T 2>&1 || rc=$?; cd $W
  log "$br: cargo test rc=$rc"; awk '/^test result:|FAILED|panicked/' $T
  log "$br: tests passed $(awk '/^test result/ {p+=$4; f+=$6} END {print p", failed " f}' $T)"
done
log "end 08-fastga-rs"
