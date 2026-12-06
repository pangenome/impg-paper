#!/bin/bash
# Run the refine unit tests of the fix branch against the main implementation: they must fail.
# Usage: 06-new-tests-on-main.sh REFINE_RS_WITH_NEW_TESTS
set -euxo pipefail
source "$(dirname "$0")/config.sh"
NEW=$1
export PATH=$HOME/.cargo/bin:$PATH
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib"
export CARGO_TARGET_DIR=$W/target-main XDG_CACHE_HOME=$W/xdg-cache-main LD_LIBRARY_PATH=$W/target-main/release
cd $W/impg-main
git diff --quiet HEAD
log "main $(git rev-parse HEAD) with the new refine tests from $NEW"
cp $NEW src/commands/refine.rs
set +e
$TS cargo test --release --config 'profile.release.package.impg.overflow-checks=true' --lib -j $T commands::refine::tests -- --test-threads=1 > $W/test-main-newtests.log 2>&1
rc=$?
set -e
git checkout src/commands/refine.rs
git diff --quiet HEAD
grep -E '^test |^test result:|panicked' $W/test-main-newtests.log
log "cargo test exit code $rc on main with the new tests (expected non-zero)"
[ $rc -ne 0 ]
