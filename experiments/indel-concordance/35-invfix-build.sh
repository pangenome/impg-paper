#!/usr/bin/env bash
# Build the full inversion prototype on octopus01: impg branch proto/inv-full (b983f53 = fa697d1 smoothing in node orientation +
# Cargo patch to a local sweepga) with sweepga branch proto/inv-flank-rescue (bedcec5 = 97606d0 + step 4b keeps a reverse record
# only within 2 kb of the diagonal of a flanking forward anchor). Both local, not pushed. Reuses the 33-inv-build.sh build tree.
# Binaries go to /moosefs/guarracino/tools/impg-invfull-SHA7. Usage: 35-invfix-build.sh IMPG_BUNDLE SWEEPGA_BUNDLE
set -euxo pipefail
BI=$(readlink -f "$1"); BS=$(readlink -f "$2")
W=/tmp/impg-paper/invsteps; SRC=$W/impg-src; SW=$W/sweepga-src; DEPS=/tmp/impg-paper/seedfilter/deps/prefix
log() { echo "[$(date '+%F %T %Z')] $*"; }
export PATH=$HOME/.local/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib" LD_LIBRARY_PATH=$DEPS/lib CMAKE_POLICY_VERSION_MINIMUM=3.5
export XDG_CACHE_HOME=$W/xdg-cache PORTABLE=1 CARGO_TARGET_DIR=$W/target
log "start: disk $(df -h /tmp | tail -1)"
[ -d $SW ] || git clone -q "$BS" $SW
git -C $SW fetch -q "$BS" proto/inv-flank-rescue && git -C $SW checkout -q -f --detach FETCH_HEAD
git -C $SRC fetch -q "$BI" proto/inv-full && git -C $SRC checkout -q -f --detach FETCH_HEAD
cd $SRC; C=$(git rev-parse HEAD); OUT=/moosefs/guarracino/tools/impg-invfull-${C:0:7}; mkdir -p $OUT
log "build start impg $C ($(git log -1 --format=%s)), sweepga $(git -C $SW rev-parse HEAD), $(cargo --version), host $(hostname)"
cargo build --release -j 24
log "build end, disk $(df -h /tmp | tail -1)"
grep -A2 'name = "sweepga"' Cargo.lock
for f in impg gfaffix wfmash FastGA FAtoGDB GIXmake GIXrm ONEview ALNtoPAF PAFtoALN; do cp $CARGO_TARGET_DIR/release/$f $OUT/; done
echo "impg $C + sweepga $(git -C $SW rev-parse HEAD), built $(date '+%F %T %Z') on $(hostname)" > $OUT/BUILD.txt
cat $OUT/BUILD.txt
log "done"
