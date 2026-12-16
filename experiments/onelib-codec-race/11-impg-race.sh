#!/usr/bin/env bash
# Usage: W=... 11-impg-race.sh build BRANCH   (octopus01: tux hosts lack cmake, which wfmash-rs needs; deps as in build-2c123bf.sh)
#        W=... 11-impg-race.sh race DIR       (tux: DIR holds the impg build output copied from octopus01)
# build: cargo build --release of pangenome/impg at BRANCH, then copy impg and the PAFtoALN that impg's build.rs puts next to it
#        (built by fastga-rs from its deps/fastga FASTGA fork) to $W/out, with the pins and ONElib md5 it came from.
# race:  install DIR/PAFtoALN as $W/bin/PAFtoALN.impg and run 02-correct.sh impg (needs bin/*.b from 06-pr-build.sh, in/ from 01-input.sh).
set -euxo pipefail
MODE=$1; ARG=$2; W=${W:-/tmp/impg-paper/onelib-impg}; E=$(dirname $(readlink -f $0))
log() { echo "[$(date '+%F %T %Z')] $*"; }
log "start 11-impg-race $MODE $ARG on $(hostname), W=$W, load $(cut -d' ' -f1-3 /proc/loadavg)"
if [ $MODE = build ]; then
  DEPS=/tmp/impg-paper/seedfilter/deps/prefix
  export PATH=$DEPS/cmake/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
  export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
  export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
  export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib" LD_LIBRARY_PATH=$DEPS/lib XDG_CACHE_HOME=$W/xdg-cache PORTABLE=1
  export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
  export CARGO_HOME=$W/cargo-home; mkdir -p $XDG_CACHE_HOME $CARGO_HOME $W/out
  D=$W/impg.${ARG//\//_}; rm -rf $D; git clone -q --recurse-submodules -b $ARG https://github.com/pangenome/impg.git $D
  log "impg $(git -C $D rev-parse --short HEAD), $(cargo --version), gcc $(gcc -dumpfullversion), cmake $(cmake --version | head -1)"
  grep -A2 -E '^name = "(onecode|fastga-rs|sweepga)"' $D/Cargo.lock
  (cd $D && CARGO_TARGET_DIR=$D/target cargo build --release -j 32 > $W/impg.build.log 2>&1)
  log "impg built: $($D/target/release/impg --version)"
  md5sum $CARGO_HOME/git/checkouts/fastga-rs-*/6ee020e/deps/fastga/ONElib.[ch] $CARGO_HOME/git/checkouts/onecode-rs-*/2ffccd5/ONEcode/ONElib.[ch]
  cp $D/target/release/impg $D/target/release/PAFtoALN $W/out/; md5sum $W/out/*
else
  cp $ARG/PAFtoALN $W/bin/PAFtoALN.impg; md5sum $W/bin/PAFtoALN.impg $W/bin/PAFtoALN.pr $W/bin/PAFtoALN.b
  W=$W $E/02-correct.sh impg
fi
log "end 11-impg-race $MODE"
