#!/usr/bin/env bash
# Build impg origin/main on octopus01 (octopus06 has no libclang or zlib headers), binaries to octopus06:/scratch/guarracino/tmp/impg-paper/nondet/bin.
# Same environment as octopus01:/tmp/impg-paper/seqwish-hang/build-impg.sh (deps prefix, PORTABLE=1), own source and target dirs.
# Usage (octopus01): 01-build.sh COMMIT NAME [PATCH]   PATCH = optional git diff applied to the source tree (prototype only, never committed)
set -euxo pipefail
COMMIT=$1; NAME=$2; PATCH=${3:-}
W=/tmp/impg-paper/nondet; SRC=$W/impg-src-$NAME; DEPS=/tmp/impg-paper/seedfilter/deps/prefix
log() { echo "[$(date -Is)] $*"; }
# deps cmake 3.31 lost its Modules dir (2026-12-18), pip cmake 4.2.0 in ~/.local/bin instead
export PATH=$HOME/.local/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib" LD_LIBRARY_PATH=$DEPS/lib
export CMAKE_POLICY_VERSION_MINIMUM=3.5
export XDG_CACHE_HOME=$W/xdg-cache PORTABLE=1 CARGO_TARGET_DIR=$W/target-$NAME
mkdir -p $W $XDG_CACHE_HOME
[ -d $SRC ] || git clone --recursive https://github.com/pangenome/impg $SRC
git -C $SRC fetch -q origin; git -C $SRC checkout -q -f --detach $COMMIT; git -C $SRC submodule update --init --recursive
cd $SRC
[ -z "$PATCH" ] || git apply "$PATCH"
log "build start impg $(git rev-parse HEAD) $NAME, patch: ${PATCH:-none}"
cargo build --release -j 32
log "build end"
OUT=$W/bin-$NAME; mkdir -p $OUT
for f in impg gfaffix wfmash FastGA FAtoGDB GIXmake GIXrm ONEview ALNtoPAF PAFtoALN; do cp $CARGO_TARGET_DIR/release/$f $OUT/; done
cp -r $DEPS/lib $OUT/deps-lib
echo "impg $(git rev-parse HEAD) $NAME patch=${PATCH:-none}, built $(date -Is) on $(hostname)" > $OUT/BUILD.txt
rsync -a $OUT/ octopus06:/scratch/guarracino/tmp/impg-paper/nondet/bin-$NAME/
log "done"
