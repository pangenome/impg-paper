#!/usr/bin/env bash
# The Test Suite job of ragc CI on lambda01: cargo test --workspace, cargo fmt --check, cargo clippy -D warnings, at a commit.
# Usage: 10-ragc-ci.sh REF JOBS   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
D=$X/ragc-v2; REF=$1; J=$2
git -C "$D" fetch origin "+refs/heads/*:refs/remotes/origin/*"; git -C "$D" checkout -f --detach "$REF"
source "$ROOT/ci-tmp/env.sh"; cd "$D"
log "start ragc CI at $(git rev-parse HEAD)"
rc=0; nice cargo test --workspace -j "$J" > "$X/ragc-ci.test.log" 2>&1 || rc=$?
log "cargo test exit $rc: $(grep -c '^test result: ok' "$X/ragc-ci.test.log") ok, $(grep -c '^test result: FAILED' "$X/ragc-ci.test.log") failed result lines"
rf=0; cargo fmt --all -- --check > "$X/ragc-ci.fmt.log" 2>&1 || rf=$?
rc2=0; nice cargo clippy --all-targets -j "$J" -- -D warnings > "$X/ragc-ci.clippy.log" 2>&1 || rc2=$?
log "end ragc CI: test $rc, fmt $rf, clippy $rc2"
