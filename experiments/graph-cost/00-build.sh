#!/usr/bin/env bash
# Builds impg origin/main merged with origin/fix/unchop-after-gfaffix (local merge commit, not pushed) into $GC/impg-target.
set -euxo pipefail
S=$(cd "$(dirname "$0")" && pwd); source "$S/config.sh"; source "$ROOT/ci-tmp/env.sh"
D=$GC/impg
[ -d "$D" ] || git clone -q https://github.com/pangenome/impg.git "$D"
cd "$D"; git fetch -q origin
git checkout -q --detach origin/main
git -c user.name=graph-cost -c user.email=none merge -q --no-edit origin/fix/unchop-after-gfaffix
git submodule update --init --recursive -q
log "building impg $(git rev-parse HEAD) = main $(git rev-parse --short origin/main) + fix/unchop-after-gfaffix $(git rev-parse --short origin/fix/unchop-after-gfaffix)"
export CARGO_TARGET_DIR=$GC/impg-target XDG_CACHE_HOME=$GC/cache
timed "$GC/build.tsv" impg taskset -c "$CORES" cargo build --release
"$IMPG" --version
