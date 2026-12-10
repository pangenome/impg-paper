#!/usr/bin/env bash
# Fresh build of impg main ea6c6e2 on octopus01 in its own directory (no running binary is replaced), copied to the yeast11-cer work dir.
# Same recipe as /tmp/impg-paper/build-2c123bf.sh (2026-12-08 sweep): static htslib from the seedfilter deps, PORTABLE=1.
set -euxo pipefail
COMMIT=ea6c6e261278064342360a3dab4a5488bf74624e
B=/tmp/impg-paper/impg-${COMMIT:0:7}
SRC=$B/src
DEPS=$B/deps/prefix
OUT=/tmp/impg-paper/syng-chain-gap-cer/bin
log() { echo "[$(TZ=America/Phoenix date '+%F %T %Z')] $*"; }
[ "$(hostname -s)" = octopus01 ]
[ ! -e $OUT/impg ] || { log "$OUT/impg exists, refusing to replace it"; exit 1; }
mkdir -p $B/deps $OUT
[ -f $DEPS/lib/libhts.a ] || cp -a /tmp/impg-paper/seedfilter/deps/prefix $DEPS
export PATH=$DEPS/cmake/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib" LD_LIBRARY_PATH=$DEPS/lib XDG_CACHE_HOME=$B/xdg-cache PORTABLE=1
[ -d $SRC ] || git clone --recursive https://github.com/pangenome/impg $SRC
git -C $SRC fetch -q origin
git -C $SRC checkout -q --detach $COMMIT
git -C $SRC submodule update --init --recursive
[ "$(git -C $SRC rev-parse HEAD)" = $COMMIT ]
git -C $SRC status --porcelain --ignore-submodules=none | tee $B/status.txt
[ ! -s $B/status.txt ]
log "build start $COMMIT ($(cargo --version))"
cd $SRC && cargo build --release -j 32
log "build end"
cp target/release/impg $OUT/impg
echo $COMMIT > $OUT/COMMIT
$OUT/impg --version
ldd $OUT/impg
log "done: $OUT/impg"
