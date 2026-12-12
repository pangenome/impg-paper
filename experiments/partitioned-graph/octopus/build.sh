#!/usr/bin/env bash
# Build impg at #417 (34be92a) and #424 (b710780) on octopus01 into W/bin-<commit>/{bin,libexec/impg}.
set -euxo pipefail
W=/tmp/impg-paper/partbench; SRC=$W/src; DEPS=/tmp/impg-paper/impg-2c123bf/deps/prefix
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
export PATH=$DEPS/cmake/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib" LD_LIBRARY_PATH=$DEPS/lib
export XDG_CACHE_HOME=$W/xdg-cache PORTABLE=1
mkdir -p $W $XDG_CACHE_HOME
[ -d $SRC ] || git clone --recursive https://github.com/pangenome/impg $SRC
git -C $SRC fetch -q origin
for c in ${COMMITS:-34be92a b710780}; do
  git -C $SRC checkout -q --detach $c
  git -C $SRC submodule update --init --recursive
  log "build $c start $(git -C $SRC rev-parse HEAD)"
  (cd $SRC && cargo build --release -j 32)
  log "build $c end"
  B=$W/bin-$c; rm -rf $B; mkdir -p $B/bin $B/libexec/impg
  cp $SRC/target/release/impg $B/bin/
  for b in ALNtoPAF FAtoGDB FastGA GIXmake GIXrm ONEview PAFtoALN wfmash gfaffix; do cp $SRC/target/release/$b $B/libexec/impg/; done
  $B/bin/impg --version
done
touch $W/build.${COMMITS:+${COMMITS// /-}.}done
