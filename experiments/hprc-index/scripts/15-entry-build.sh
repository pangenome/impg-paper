#!/usr/bin/env bash
# impg 46ffa18 with NAME.patch, same recipe and host as the 46ffa18 build. octopus01, 15-entry-build.sh entry28 | short28
# entry28: 28 byte tree entry. short28: the same, and on disk differences and lengths in place of coordinates (branch perf/index-entry-size).
set -euxo pipefail
P=/moosefs/guarracino/tmp/impg-paper/hprc-index; N=$1; W=$P/build-$N; SRC=$W/impg-src; DEPS=/tmp/impg-paper/seedfilter/deps/prefix; OUT=/moosefs/guarracino/tools/impg-$N
log() { echo "[$(date '+%F %T %Z')] $*"; }
export PATH=$HOME/.local/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib" LD_LIBRARY_PATH=$DEPS/lib CMAKE_POLICY_VERSION_MINIMUM=3.5
export XDG_CACHE_HOME=$W/xdg-cache PORTABLE=1 CARGO_TARGET_DIR=$W/target
mkdir -p $W $OUT; [ -d $SRC ] || { log "copy the 46ffa18 build"; cp -a $P/build-46ffa18/. $W/; }
cd $SRC; git checkout -q -f 46ffa18; git apply $P/main-src/$N.patch; git diff --stat
log "build start $(cargo --version)"; cargo build --release -j 24; log "build end"
cp $CARGO_TARGET_DIR/release/impg $OUT/; echo "impg $(git rev-parse HEAD) + $N.patch md5 $(md5sum < $P/main-src/$N.patch | cut -c1-32), built $(date '+%F %T %Z') on $(hostname), PORTABLE=1" | tee $OUT/BUILD.txt; log "done"
