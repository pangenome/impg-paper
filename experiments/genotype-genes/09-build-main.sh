#!/usr/bin/env bash
# Build impg at a commit of main that contains 58263f5 (#410, refine on a SYNG index) in this work directory.
# Usage: 09-build-main.sh COMMIT CORES   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
C=$1; D=$W/impg-${C:0:7}
log "start build impg $C in $D"
[ -d "$D" ] || git clone "$IMPG_REPO" "$D"
git -C "$D" fetch origin
git -C "$D" checkout --detach "$C"
git -C "$D" merge-base --is-ancestor 58263f5 HEAD || { log "$C does not contain 58263f5"; exit 1; }
git -C "$D" submodule update --init --recursive
(source "$ROOT/ci-tmp/env.sh"; cd "$D" && taskset -c "$2" cargo build --release -j "$(taskset -c "$2" nproc)")   # lambda01 build env (the Guix daemon refuses connections)
log "end build: $("$D/target/release/impg" --version), commit $(git -C "$D" rev-parse HEAD)"
