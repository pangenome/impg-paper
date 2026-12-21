#!/usr/bin/env bash
# Builds on lambda01 (cores 96-127, htslib and jemalloc of $Y/deps/prefix as yeast235 00-build.sh):
#   FIX: impg fix/syng-missing-pairs 3bb2a37 (one walk seed per query syncmer), from main 9d150ec;
#   DBG: impg 9d150ec plus debug-ends.patch (prints one DEBUGENDS line per realigned chain when SYNG_DEBUG_ENDS is set).
# Then the SYNG unit tests of FIX (cargo test --lib syng, separate target dir). Usage: 01-build.sh
set -euxo pipefail
source "$(dirname "$0")/config.sh"
DEPS=$Y/deps/prefix
export PATH=$HOME/.cargo/bin:$PATH CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib" RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib"
build() {  # DIR COMMIT [PATCH]
  [ -d $1 ] || git clone https://github.com/pangenome/impg.git $1
  git -C $1 fetch origin fix/syng-missing-pairs main
  git -C $1 checkout --detach $2; git -C $1 submodule update --init --recursive
  [ -z "${3:-}" ] || git -C $1 apply $3
  log "build $1 at $(git -C $1 rev-parse --short HEAD)${3:+ + $3}"
  (cd $1 && taskset -c 96-127 cargo build --release -j 16)
}
build $Y/impg-syng-missing 3bb2a37
build $Y/impg-syng-debug 9d150ec $W/scripts/debug-ends.patch
(cd $Y/impg-syng-missing && CARGO_TARGET_DIR=$Y/impg-syng-missing/target-test taskset -c 96-127 cargo build --release -j 16 \
  && CARGO_TARGET_DIR=$Y/impg-syng-missing/target-test taskset -c 96-127 cargo test --release -j 16 --lib syng) > $W/logs/01-test.log 2>&1
log "FIX tests: $(grep 'test result' $W/logs/01-test.log)"
