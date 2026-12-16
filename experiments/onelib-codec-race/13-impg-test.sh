#!/usr/bin/env bash
# Usage (octopus01, after 11-impg-race.sh build): 13-impg-test.sh. cargo test --release --no-fail-fast of the impg build tree,
# with the same environment as the build. octopus01 has no /usr/bin/time, so the local_compression_testbed controls skip there.
set -euxo pipefail
W=/tmp/impg-paper/onelib-impg; DEPS=/tmp/impg-paper/seedfilter/deps/prefix
export PATH=$DEPS/cmake/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib" LD_LIBRARY_PATH=$DEPS/lib XDG_CACHE_HOME=$W/xdg-cache PORTABLE=1
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include" CARGO_HOME=$W/cargo-home
D=$W/impg.deps_onecode-ae38ddc; cd $D; mkdir -p tmp; export TMPDIR=$D/tmp
date; rc=0; CARGO_TARGET_DIR=$D/target timeout 3600 cargo test --release -j 32 --no-fail-fast > $W/impg.test.log 2>&1 || rc=$?; echo rc=$rc; date
awk "/^test result/ {p+=\$4; f+=\$6} END {print \"passed\", p, \"failed\", f}" $W/impg.test.log; grep -E "^    [a-z_:]+$" $W/impg.test.log || test $? = 1   # 1 = no failed test names
