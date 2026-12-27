#!/usr/bin/env bash
# impg at commit $C on lambda01, from a copy of a tree with a warm target directory. Usage: 01-build.sh WARM_TREE   (writes $W/build.done)
set -euxo pipefail
source "$(dirname "$0")/config.sh"; source $Y/ci-tmp/env.sh
trap 'echo $? > $W/build.done' EXIT; rm -f $W/build.done
[ -d $SRC ] || cp -a --reflink=auto $1 $SRC
cd $SRC; git fetch -q https://github.com/pangenome/impg $C; git checkout -q -f --detach $C; git submodule update --init --recursive
log "source $(git rev-parse HEAD), tree $(git rev-parse HEAD^{tree}), untracked: $(git status --porcelain | tr '\n' ' ')"
[ "$(git rev-parse HEAD)" = $C ]; [ -z "$(git status --porcelain --untracked-files=no)" ]
export LD_LIBRARY_PATH=target/release:$DEPS/lib
taskset -c $CORES nice -n 10 cargo build --release -j 48
log "built $($IMPG --version), md5 $(md5sum < $IMPG | cut -c1-32)"
