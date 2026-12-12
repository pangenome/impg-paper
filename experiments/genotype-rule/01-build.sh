#!/usr/bin/env bash
# Build impg at a commit of pangenome/impg, optionally with a patch (git format-patch output) applied on top.
# Usage: 01-build.sh NAME COMMIT [PATCH]   (lambda01; builds in $R/impg-NAME)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
NAME=$1; C=$2; P=${3:-}; D=$R/impg-$NAME
log "start build $NAME: commit $C, patch ${P:-none}, in $D, cores $CORES"
[ -d "$D/.git" ] || { if [ -d "$R/impg-main/.git" ]; then cp -a "$R/impg-main" "$D"; else git clone "$IMPG_REPO" "$D"; fi; }   # copy keeps target/ for an incremental build
git -C "$D" fetch origin; git -C "$D" checkout --force --detach "$C"; git -C "$D" submodule update --init --recursive
[ -z "$P" ] || git -C "$D" apply --verbose "$P"
(source "$ROOT/ci-tmp/env.sh"; cd "$D" && taskset -c "$CORES" cargo build --release -j "$(taskset -c "$CORES" nproc)")   # lambda01 build env (the Guix daemon refuses connections)
log "end build $NAME: $("$D/target/release/impg" --version), commit $(git -C "$D" rev-parse HEAD), diff $(git -C "$D" diff --stat | tail -1)"
