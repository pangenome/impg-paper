#!/usr/bin/env bash
# Build impg main 2c123bf in its own directory on octopus01, with its own XDG cache (sweepga build.rs uses ~/.cache/sweepga otherwise).
set -euxo pipefail
W=/tmp/impg-paper/sweepga-filter
COMMIT=2c123bf
SRC=$W/impg-$COMMIT
DEPS=$W/deps/prefix
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
mkdir -p $W/deps
[ -f $DEPS/lib/libhts.a ] || cp -a /tmp/impg-paper/seedfilter/deps/prefix $DEPS
export PATH=$DEPS/cmake/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib"
export LD_LIBRARY_PATH=$DEPS/lib
export XDG_CACHE_HOME=$W/xdg-cache PORTABLE=1 CARGO_TARGET_DIR=$SRC/target
mkdir -p $XDG_CACHE_HOME
[ -d $SRC ] || git clone --recursive https://github.com/pangenome/impg $SRC
git -C $SRC fetch -q origin
git -C $SRC checkout -q --detach $COMMIT
git -C $SRC submodule update --init --recursive
log "build start commit $(git -C $SRC rev-parse HEAD)"
cd $SRC
cargo build --release -j 32
log "build end"
$SRC/target/release/impg --version
ldd $SRC/target/release/impg
touch $W/build.done
log "done"
