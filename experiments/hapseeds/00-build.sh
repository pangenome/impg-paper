#!/usr/bin/env bash
# Build impg main (a38babd: partition fixes #396 and #397 merged) in a git worktree of the yeast235 impg clone.
# Usage: 00-build.sh   (on lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
COMMIT=a38babd7ecb21dbe5a71a70f36055cf413eb6fb2
CLONE=$ROOT/impg-d98a430
mkdir -p "$W/logs"
git -C "$CLONE" fetch origin
[ -d "$IMPG_DIR" ] || git -C "$CLONE" worktree add --detach "$IMPG_DIR" "$COMMIT"
git -C "$IMPG_DIR" checkout --detach "$COMMIT"
git -C "$IMPG_DIR" submodule update --init --recursive
cd "$IMPG_DIR"
log "build impg $(git rev-parse HEAD) in $IMPG_DIR on CPUs $CPUS"
$PIN cargo build --release -j 32
{ echo "impg_commit $(git rev-parse HEAD)"; "$IMPG" --version; rustc --version; uname -a; } | tee "$W/logs/versions.txt"
ldd "$IMPG" | tee -a "$W/logs/versions.txt"
