#!/bin/bash
# Build impg from a source tree, then run the CI test suite and clippy, with private target and cache dirs.
# Usage: 05-impg-build-test.sh SOURCE_DIR LABEL [build-only]
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SRC=$1
LABEL=$2
MODE=${3:-all}
[ $MODE = all ] || [ $MODE = build-only ]
export PATH=$HOME/.cargo/bin:$PATH
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib"
export CARGO_TARGET_DIR=$W/target-$LABEL
export XDG_CACHE_HOME=$W/xdg-cache-$LABEL
# Tests write fixed paths under TMPDIR: one TMPDIR per build, so two runs never share them.
export TMPDIR=$W/tmp-$LABEL
mkdir -p $TMPDIR
export LD_LIBRARY_PATH=$CARGO_TARGET_DIR/release
# scripts/local_compression_testbed.py finds impg through CARGO_BIN_EXE_impg or <repo>/target/release,
# so with a private CARGO_TARGET_DIR it must be told where the binary is.
export CARGO_BIN_EXE_impg=$CARGO_TARGET_DIR/release/impg
mkdir -p $XDG_CACHE_HOME
cd $SRC
log "start $LABEL: commit $(git rev-parse HEAD), diff vs HEAD: $(git diff --stat | tail -1)"
rustc --version
cargo --version
CFG=(--config 'profile.release.package.impg.overflow-checks=true')
log "$LABEL build"
$TS cargo build --release -j $T
$CARGO_TARGET_DIR/release/impg --version
if [ $MODE = build-only ]; then log "end $LABEL (build only)"; exit 0; fi
log "$LABEL tests (CI: --lib --bins --tests, one test thread, then --doc; plus --no-fail-fast for complete counts)"
$TS cargo test --release "${CFG[@]}" --lib --bins --tests --no-fail-fast -j $T -- --test-threads=1 2>&1 | tee $W/test-$LABEL.log
$TS cargo test --release "${CFG[@]}" --doc --no-fail-fast -j $T 2>&1 | tee $W/doctest-$LABEL.log
log "$LABEL test result lines:"
grep '^test result:' $W/test-$LABEL.log $W/doctest-$LABEL.log
log "$LABEL clippy (CI: --release --all-targets)"
$TS cargo clippy --release --all-targets -j $T 2>&1 | tee $W/clippy-$LABEL.log
log "$LABEL clippy warnings: $(grep -c '^warning' $W/clippy-$LABEL.log), errors: $(grep -c '^error' $W/clippy-$LABEL.log)"
log "end $LABEL"
