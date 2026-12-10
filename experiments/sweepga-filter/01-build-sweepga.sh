#!/usr/bin/env bash
# Build the sweepga CLI at the commit impg 2c123bf pins (c512e41), in its own directory, to filter raw PAFs with every filter option
# (impg align hides --scaffold-overlap, --min-scaffold-identity, --no-adaptive-scaffolds, --scaffolds-only).
set -euxo pipefail
W=/tmp/impg-paper/sweepga-filter
REV=c512e41adabce366cdfa3073aa1c6c840081a727
SRC=$W/sweepga-c512e41
DEPS=$W/deps/prefix
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
export PATH=$DEPS/cmake/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib"
export LD_LIBRARY_PATH=$DEPS/lib
export XDG_CACHE_HOME=$W/xdg-cache-sweepga PORTABLE=1 CARGO_TARGET_DIR=$SRC/target
mkdir -p $XDG_CACHE_HOME
[ -d $SRC ] || git clone https://github.com/pangenome/sweepga $SRC
git -C $SRC checkout -q --detach $REV
git -C $SRC submodule update --init --recursive
log "build start commit $(git -C $SRC rev-parse HEAD)"
cd $SRC
cargo build --release --locked -j 32 --bin sweepga
log "build end"
$SRC/target/release/sweepga --version
touch $W/build-sweepga.done
log "done"
