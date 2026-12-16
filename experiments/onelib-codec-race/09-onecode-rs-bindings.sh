#!/usr/bin/env bash
# Usage: W=... LIBCLANG_PATH=... 09-onecode-rs-bindings.sh BRANCH. Regenerate the pre-generated src/bindings.rs of pangenome/onecode-rs
# with bindgen (cargo build --features regenerate-bindings) at main and at BRANCH. Main must reproduce its committed src/bindings.rs,
# so the same bindgen setup is valid for BRANCH, whose OUT_DIR bindings are copied to $W/bindings.BRANCH.rs.
set -euxo pipefail
BR=$1; W=${W:-/mnt/nvme3n1/guarracino/impg-paper/onecode-rs-pr}; export PATH=$HOME/.cargo/bin:$PATH
log() { echo "[$(date '+%F %T %Z')] $*"; }
log "start 09-onecode-rs-bindings on $(hostname), $(cargo --version), LIBCLANG_PATH=$LIBCLANG_PATH, load $(cut -d' ' -f1-3 /proc/loadavg)"
mkdir -p $W
for b in main $BR; do D=$W/onecode-rs.$b; rm -rf $D
  git clone -q -b $b https://github.com/pangenome/onecode-rs.git $D
  log "$b: onecode-rs $(git -C $D rev-parse --short HEAD), ONElib.c $(md5sum < $D/ONEcode/ONElib.c), ONElib.h $(md5sum < $D/ONEcode/ONElib.h)"
  (cd $D && CARGO_TARGET_DIR=$D/target cargo build --release --features regenerate-bindings > $W/bindings.$b.build.log 2>&1)
  G=$(ls $D/target/release/build/onecode-*/out/bindings.rs); cp $G $W/bindings.$b.rs
  log "$b: generated $(md5sum < $W/bindings.$b.rs), committed src/bindings.rs $(md5sum < $D/src/bindings.rs)"
done
cmp $W/bindings.main.rs $W/onecode-rs.main/src/bindings.rs
log "main: regenerated bindings equal the committed ones; diff of committed main bindings vs $BR regenerated:"
rc=0; diff $W/onecode-rs.main/src/bindings.rs $W/bindings.$BR.rs || rc=$?; test $rc -le 1   # 1 = files differ, 2 = error
log "end 09-onecode-rs-bindings"
