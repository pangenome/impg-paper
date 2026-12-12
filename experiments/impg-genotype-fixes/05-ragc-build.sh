#!/usr/bin/env bash
# Build ragc-cli of AndreaGuarracino/ragc at a commit in $X/ragc-<name> (lambda01 build env).
# Usage: 05-ragc-build.sh NAME REF JOBS   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
N=$1; REF=$2; J=$3; D=$X/ragc-$N
log "start build ragc $REF in $D"
[ -d "$D" ] || git clone https://github.com/AndreaGuarracino/ragc "$D"
git -C "$D" fetch origin "+refs/heads/*:refs/remotes/origin/*"
git -C "$D" checkout --detach "$REF"
(source "$ROOT/ci-tmp/env.sh"; cd "$D" && nice cargo build --release -p ragc-cli -j "$J")
log "end build ragc: commit $(git -C "$D" rev-parse HEAD), binary $(ls "$D"/target/release/ragc)"
