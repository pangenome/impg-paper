#!/usr/bin/env bash
# Build impg at a commit or branch of pangenome/impg in $X/impg-<name>, with the lambda01 build env (the Guix daemon refuses connections).
# Usage: 01-build.sh NAME REF JOBS   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
N=$1; REF=$2; J=$3; D=$X/impg-$N
log "start build impg $REF in $D, $J jobs"
[ -d "$D" ] || git clone https://github.com/pangenome/impg "$D"
git -C "$D" fetch origin "+refs/heads/*:refs/remotes/origin/*"
git -C "$D" checkout --detach "$REF"
git -C "$D" submodule update --init --recursive
(source "$ROOT/ci-tmp/env.sh"; cd "$D" && nice cargo build --release -j "$J")
log "end build: $("$D/target/release/impg" --version), commit $(git -C "$D" rev-parse HEAD)"
