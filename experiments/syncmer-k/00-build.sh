#!/usr/bin/env bash
# Build impg at one commit of main (must contain a38babd, the #399 masking) in the syncmer-k work directory.
# Usage: 00-build.sh COMMIT   (lambda01, pinned with taskset by the caller)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
C=$1
SK=$ROOT/ci-tmp/syncmer-k
D=$SK/impg-${C:0:7}
log "start build impg $C in $D"
[ -d "$D" ] || git clone "$IMPG_REPO" "$D"
git -C "$D" fetch origin
git -C "$D" checkout --detach "$C"
git -C "$D" merge-base --is-ancestor a38babd HEAD || { log "$C does not contain a38babd"; exit 1; }
git -C "$D" submodule update --init --recursive
(cd "$D" && cargo build --release -j 32)
log "end build: $("$D/target/release/impg" --version), commit $(git -C "$D" rev-parse HEAD)"
