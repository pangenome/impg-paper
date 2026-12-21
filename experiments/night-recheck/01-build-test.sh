#!/usr/bin/env bash
# octopus01: build impg main and the TPA branch, then run every cargo test of both and of the tpa branch. Usage: 01-build-test.sh
set -euxo pipefail
source $(dirname $0)/config.sh
DEPS=/tmp/impg-paper/seedfilter/deps/prefix
export PATH=$HOME/.local/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib" LD_LIBRARY_PATH=$DEPS/lib CMAKE_POLICY_VERSION_MINIMUM=3.5 PORTABLE=1
for c in $MAIN $TPAB; do
  W=$N/build-${c:0:7}; mkdir -p $W/xdg $W/tmp; export XDG_CACHE_HOME=$W/xdg CARGO_TARGET_DIR=$W/target TMPDIR=$W/tmp
  [ -d $W/src ] || git clone --recursive https://github.com/pangenome/impg $W/src
  cd $W/src; git fetch -q origin; git checkout -q -f --detach $c; git submodule update --init --recursive
  log "build $c"; cargo build --release -j 40; $W/target/release/impg --version
  touch $N/build-${c:0:7}.done
done
[ -d $N/tpa-src ] || git clone https://github.com/AndreaGuarracino/tpa $N/tpa-src
echo -e "repo\tcommit\ttest_exit\tpassed\tfailed" > $N/tests.tsv
t() { local rc=0; cargo test --release --no-fail-fast -j 40 > $N/logs/test.$1.log 2>&1 || rc=$?
  echo -e "$1\t$(git rev-parse --short HEAD)\t$rc\t$(awk '/^test result/{p+=$4; f+=$6} END{print p+0 "\t" f+0}' $N/logs/test.$1.log)" >> $N/tests.tsv; }
cd $N/tpa-src; git checkout -q -f --detach 93988387c57a7300cc7a6215f8cd0b4076fb44ac; export CARGO_TARGET_DIR=$N/tpa-target; t tpa
for c in $MAIN $TPAB; do W=$N/build-${c:0:7}; cd $W/src; export XDG_CACHE_HOME=$W/xdg CARGO_TARGET_DIR=$W/target-test TMPDIR=$W/tmp; t impg-${c:0:7}; done
cat $N/tests.tsv; touch $N/01.done; log done
