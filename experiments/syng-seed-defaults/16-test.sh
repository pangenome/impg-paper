#!/usr/bin/env bash
# cargo test --release syng of the RULE build, with TMPDIR in $W/tmp (the /tmp directory of one test belongs to another user on lambda01). Usage: 16-test.sh
set -euxo pipefail
source "$(dirname "$0")/config.sh"
DEPS=$Y/deps/prefix; mkdir -p $W/tmp; rm -f $W/logs/test.rule.done
export TMPDIR=$W/tmp PATH=$HOME/.cargo/bin:$PATH CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib" RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib"
cd $Y/impg-chain-rule; r=0; taskset -c $CORES cargo test --release -j 16 --no-fail-fast syng || r=$?; echo $r > $W/logs/test.rule.done
