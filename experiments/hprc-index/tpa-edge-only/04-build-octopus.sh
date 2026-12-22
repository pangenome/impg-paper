#!/usr/bin/env bash
# Build impg COMMIT (feat/tpa-edge-projection) on octopus01 (Debian 10) into /moosefs/guarracino/tools/impg-tpaedge, as hprc-index/scripts/00-build.sh.
# Usage: 04-build-octopus.sh COMMIT
set -euxo pipefail
COMMIT=$1
W=/moosefs/guarracino/tmp/impg-paper/hprc-index/build-tpaedge; SRC=$W/impg-src; DEPS=/tmp/impg-paper/seedfilter/deps/prefix; OUT=/moosefs/guarracino/tools/${2:-impg-tpaedge}
log() { echo "[$(date '+%F %T %Z')] $*"; }
export PATH=$HOME/.local/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib" LD_LIBRARY_PATH=$DEPS/lib CMAKE_POLICY_VERSION_MINIMUM=3.5
export TMPDIR=$W/tmp; export XDG_CACHE_HOME=$W/xdg-cache PORTABLE=1 CARGO_TARGET_DIR=$W/target
mkdir -p $W $W/tmp $XDG_CACHE_HOME $OUT
[ -d $SRC ] || git clone --recursive https://github.com/pangenome/impg $SRC
git -C $SRC fetch -q origin; git -C $SRC checkout -q -f --detach $COMMIT; git -C $SRC submodule update --init --recursive
cd $SRC
log "build start impg $(git rev-parse HEAD), $(cargo --version), host $(hostname)"
cargo build --release -j 40
log "build end"
cp $CARGO_TARGET_DIR/release/impg $OUT/
echo "impg $(git rev-parse HEAD), built $(date '+%F %T %Z') on $(hostname), PORTABLE=1" > $OUT/BUILD.txt
cat $OUT/BUILD.txt; ldd $OUT/impg
log "done"
CARGO_TARGET_DIR=$W/target-test cargo test --release -j 40 --lib --test test_refine_approximate --test test_refine_joint_flanks --test test_tpa_path --test test_query_outputs_alignment 2>&1 | grep -E "^test result|FAILED|panicked|^error" | cut -c1-300
