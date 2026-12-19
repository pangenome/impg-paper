#!/usr/bin/env bash
# Build impg COMMIT on octopus01 (env of /tmp/impg-paper/detdefault/01-build-test.sh) and copy impg and its helper
# binaries to /moosefs/guarracino/tools/impg-main-SHA7, so the Debian 10 octopus nodes can run them. Usage: [W=BUILDDIR] build.sh COMMIT
# (W defaults to /tmp/impg-paper/fig3-SHA7; 69a9964 used /moosefs, octopus01 / had 1.8 GB free)
set -euxo pipefail
COMMIT=$1; S7=${COMMIT:0:7}
W=${W:-/tmp/impg-paper/fig3-$S7}; SRC=$W/impg-src; DEPS=/tmp/impg-paper/seedfilter/deps/prefix; OUT=/moosefs/guarracino/tools/impg-main-$S7
log() { echo "[$(date '+%F %T %Z')] $*"; }
export PATH=$HOME/.local/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib" LD_LIBRARY_PATH=$DEPS/lib CMAKE_POLICY_VERSION_MINIMUM=3.5
export XDG_CACHE_HOME=$W/xdg-cache PORTABLE=1 CARGO_TARGET_DIR=$W/target
mkdir -p $W $XDG_CACHE_HOME $OUT
[ -d $SRC ] || git clone --recursive https://github.com/pangenome/impg $SRC
git -C $SRC fetch -q origin; git -C $SRC checkout -q -f --detach $COMMIT; git -C $SRC submodule update --init --recursive
cd $SRC
log "build start impg $(git rev-parse HEAD), $(cargo --version), host $(hostname)"
cargo build --release -j 24
log "build end"
for f in impg gfaffix wfmash FastGA FAtoGDB GIXmake GIXrm ONEview ALNtoPAF PAFtoALN; do cp $CARGO_TARGET_DIR/release/$f $OUT/; done
echo "impg $(git rev-parse HEAD), built $(date '+%F %T %Z') on $(hostname)" > $OUT/BUILD.txt
cat $OUT/BUILD.txt; $OUT/impg --version; ldd $OUT/impg
log "done"
