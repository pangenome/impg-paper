#!/usr/bin/env bash
# Build one impg commit from a git bundle of the local worktree, in a copy of the 0e25462 checkout (vendored submodules and
# target dir reused, so the build is incremental).
# Usage: 00-build.sh NAME BUNDLE REF CORES   (lambda01; binary at $M/impg-NAME/target/release/impg)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
NAME=$1; BUNDLE=$2; REF=$3; CORES=$4
M=$ROOT/ci-tmp/genotype-mask
D=$M/impg-$NAME
log "start build $NAME: bundle $BUNDLE ref $REF cores $CORES"
[ -d "$D" ] || cp -a "$ROOT/ci-tmp/syncmer-k/impg-0e25462" "$D"
cd "$D"
git fetch "$BUNDLE" "$REF"
git checkout -f --detach FETCH_HEAD
git submodule update --init --recursive
log "commit $(git log --oneline -1)"
taskset -c "$CORES" cargo build --release -j "$(taskset -c "$CORES" nproc)"
log "end build $NAME: $(target/release/impg --version)"
