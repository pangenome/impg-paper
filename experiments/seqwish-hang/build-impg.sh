#!/usr/bin/env bash
# Build impg at a commit, optionally with one pangenome crate (seqwish or gfasort) taken from a git branch instead of the Cargo.lock pin.
# Usage: build-impg.sh <impg commit> <name> [branch [crate, default seqwish]]   (on octopus01; binary goes to /moosefs/guarracino/tools/impg-<name>/impg)
# The [patch] edit of Cargo.toml exists only in this build tree and is never committed.
set -euxo pipefail
COMMIT=$1; NAME=$2; SWBRANCH=${3:-}; CRATE=${4:-seqwish}
W=/tmp/impg-paper/seqwish-hang
SRC=$W/impg-src
DEPS=/tmp/impg-paper/seedfilter/deps/prefix
OUT=/moosefs/guarracino/tools/impg-$NAME
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
mkdir -p $W $OUT
export PATH=$DEPS/cmake/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib"
export LD_LIBRARY_PATH=$DEPS/lib
export XDG_CACHE_HOME=$W/xdg-cache PORTABLE=1 CARGO_TARGET_DIR=$W/target
mkdir -p $XDG_CACHE_HOME
[ -d $SRC ] || git clone --recursive https://github.com/pangenome/impg $SRC
git -C $SRC fetch -q origin
git -C $SRC checkout -q -f --detach $COMMIT
git -C $SRC submodule update --init --recursive
cd $SRC
if [ -n "$SWBRANCH" ]; then
  SW=$W/$CRATE-src; [ -d $SW ] || git clone -q https://github.com/pangenome/$CRATE $SW
  git -C $SW fetch -q origin "$SWBRANCH"; git -C $SW checkout -q -f --detach FETCH_HEAD
  log "$CRATE $SWBRANCH at $(git -C $SW rev-parse HEAD)"
  printf '\n[patch."https://github.com/pangenome/%s"]\n%s = { path = "%s" }\n' "$CRATE" "$CRATE" "$SW" >> Cargo.toml
  cargo update -p $CRATE
fi
log "build start impg $(git rev-parse HEAD), $CRATE ${SWBRANCH:-from Cargo.lock}"
cargo build --release -j 32
log "build end"
# impg runs gfaffix (and wfmash, FastGA utilities) from its own directory
for f in impg gfaffix wfmash FastGA FAtoGDB GIXmake GIXrm ONEview ALNtoPAF PAFtoALN; do cp $CARGO_TARGET_DIR/release/$f $OUT/; done
$OUT/impg --version
if [ -n "$SWBRANCH" ]; then SWV="$SWBRANCH $(git -C $W/$CRATE-src rev-parse HEAD)"; else SWV="Cargo.lock $(grep -A2 "name = \"$CRATE\"" Cargo.lock | grep -o "#[0-9a-f]*")"; fi
echo "impg $(git rev-parse HEAD) $CRATE=$SWV, built $(TZ=MST7 date '+%F %T MST') on $(hostname)" > $OUT/BUILD.txt
git checkout -- Cargo.toml Cargo.lock
log "done"
