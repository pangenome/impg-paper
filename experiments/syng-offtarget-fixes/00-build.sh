#!/usr/bin/env bash
# Build impg feat/syng-scaffold-flank (de62091, from feat/syng-min-scaffold-mass 6b3c7e9) on lambda01, cores 64-127, with the
# htslib and jemalloc of $Y/deps/prefix (yeast235 00-build.sh). Usage: 00-build.sh
set -euxo pipefail
source "$(dirname "$0")/config.sh"
DEPS=$Y/deps/prefix
export PATH=$HOME/.cargo/bin:$PATH CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib" RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib"
cd $Y/impg-scaffold-flank
test "$(git rev-parse HEAD)" = de620910bb3c5e008d3a03bd02147e9b0385ab51
log "start build $(git rev-parse HEAD)"
taskset -c $CORES cargo build --release -j 32
log "end build: $($FLANK --version)"
