#!/usr/bin/env bash
# Build one impg commit from a git bundle of the local worktree, in a copy of the genotype-human 8590983 checkout
# (submodules and target dir reused, so the build is incremental).
# Usage: 00-build.sh NAME BUNDLE REF CORES   (lambda01; binary at $W/impg-NAME/target/release/impg)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
NAME=$1; BUNDLE=$2; REF=$3; CORES=$4; D=$W/impg-$NAME
log "start build $NAME: bundle $BUNDLE ref $REF cores $CORES"
[ -d "$D" ] || cp -a "$GH/impg-8590983" "$D"
cd "$D"
git fetch origin main   # the bundle needs its base commit of origin/main
git fetch "$BUNDLE" "$REF"
git checkout -f --detach FETCH_HEAD
git submodule update --init --recursive
log "commit $(git log --oneline -1)"
(source "$ROOT/ci-tmp/env.sh"; taskset -c "$CORES" cargo build --release -j "$(taskset -c "$CORES" nproc)")
log "end build $NAME: $(target/release/impg --version), commit $(git rev-parse HEAD)"
