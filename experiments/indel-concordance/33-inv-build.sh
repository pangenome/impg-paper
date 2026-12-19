#!/usr/bin/env bash
# Build local impg commits (branch proto/inv-reverse-steps, not pushed) on octopus01 from a git bundle, reusing the 32933b8 build
# tree for speed: 0a9c9e7 = 32933b8 + IMPG_SMOOTH_TRACE_DIR (dump each smoothing pass input/output GFA), fa697d1 = 0a9c9e7 +
# orientation fix in src/smooth.rs, 4eacc15 = fa697d1 + dump of the seqwish GFA before sort.
# Binaries and helpers go to /moosefs/guarracino/tools/impg-invsteps-SHA7. Usage: 33-inv-build.sh BUNDLE SHA ...
set -euxo pipefail
B=$(readlink -f "$1"); shift
W=/tmp/impg-paper/invsteps; SRC=$W/impg-src; DEPS=/tmp/impg-paper/seedfilter/deps/prefix
log() { echo "[$(date '+%F %T %Z')] $*"; }
export PATH=$HOME/.local/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib" LD_LIBRARY_PATH=$DEPS/lib CMAKE_POLICY_VERSION_MINIMUM=3.5
export XDG_CACHE_HOME=$W/xdg-cache PORTABLE=1 CARGO_TARGET_DIR=$W/target
mkdir -p $W
[ -d $SRC ] || cp -a /tmp/impg-paper/fig3-32933b8/impg-src $SRC
[ -d $W/target ] || cp -a /tmp/impg-paper/fig3-32933b8/target $W/target
[ -d $XDG_CACHE_HOME ] || cp -a /tmp/impg-paper/fig3-32933b8/xdg-cache $XDG_CACHE_HOME
git -C $SRC fetch -q "$B" proto/inv-reverse-steps
for C in "$@"; do
  OUT=/moosefs/guarracino/tools/impg-invsteps-${C:0:7}; mkdir -p $OUT
  git -C $SRC checkout -q -f --detach $C
  cd $SRC; log "build start impg $(git rev-parse HEAD) ($(git log -1 --format=%s)), $(cargo --version), host $(hostname)"
  cargo build --release -j 24
  log "build end"
  for f in impg gfaffix wfmash FastGA FAtoGDB GIXmake GIXrm ONEview ALNtoPAF PAFtoALN; do cp $CARGO_TARGET_DIR/release/$f $OUT/; done
  echo "impg $(git rev-parse HEAD), built $(date '+%F %T %Z') on $(hostname)" > $OUT/BUILD.txt
  cat $OUT/BUILD.txt
done
log "done"
