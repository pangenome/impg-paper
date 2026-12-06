#!/bin/bash
# Copy the octopus01 build dependencies (htslib, jemalloc, cmake 3.31, pkgconf) prepared by experiments/fig2-region/07-build-octopus.sh,
# then build impg at $IMPG_COMMIT from a fresh clone with private CARGO_TARGET_DIR and XDG_CACHE_HOME.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
log "start build: impg $IMPG_COMMIT in $IMPG_SRC"
[ -f $DEPS/lib/libhts.a ] || { mkdir -p $W/deps; cp -a /tmp/impg-paper/fig2-region/deps/prefix $DEPS; }
ls -la $DEPS/lib/libhts.a $DEPS/lib/libjemalloc.a $DEPS/cmake/bin/cmake $DEPS/bin/pkg-config
export PATH=$DEPS/cmake/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib"
export CARGO_TARGET_DIR=$W/target XDG_CACHE_HOME=$W/xdg-cache
mkdir -p $XDG_CACHE_HOME
[ -d $IMPG_SRC ] || git clone -q https://github.com/pangenome/impg.git $IMPG_SRC
git -C $IMPG_SRC fetch -q origin
git -C $IMPG_SRC checkout -q --detach $IMPG_COMMIT
git -C $IMPG_SRC submodule update --init --recursive -q
git -C $IMPG_SRC log --oneline -3
cmake --version; rustc --version; cargo --version
cd $IMPG_SRC
$TS cargo build --release -j $T
$IMPG --version
log "end build"
