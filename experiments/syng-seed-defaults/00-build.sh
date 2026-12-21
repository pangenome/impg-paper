#!/usr/bin/env bash
# Builds on lambda01 (htslib and jemalloc of $Y/deps/prefix, as syng-missing-pairs/01-build.sh) from the git bundle of the local branch
# BRANCH ($W/BRANCH-basename.bundle), at COMMIT, with PATCH a debug build. Usage: 00-build.sh DIR COMMIT BRANCH [PATCH]
set -euxo pipefail
source "$(dirname "$0")/config.sh"
DEPS=$Y/deps/prefix
export PATH=$HOME/.cargo/bin:$PATH CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib" RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib"
[ -d $1 ] || git clone -q $Y/impg-syng-missing $1
git -C $1 fetch -q $W/$(basename $3).bundle $3
git -C $1 checkout -q --detach $2; git -C $1 submodule update --init --recursive
[ -z "${4:-}" ] || git -C $1 apply $4
log "build $1 at $(git -C $1 rev-parse --short HEAD)${4:+ + $4}"
(cd $1 && taskset -c $CORES cargo build --release -j 24)
log "built $1/target/release/impg"; echo 0 > $W/logs/build.$(basename $1).done
