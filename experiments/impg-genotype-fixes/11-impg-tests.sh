#!/usr/bin/env bash
# Run the test targets a fix touches, in its impg build directory, at a commit.
# Usage: 11-impg-tests.sh NAME REF JOBS TEST_ARGS...   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
N=$1; REF=$2; J=$3; shift 3; D=$X/impg-$N
git -C "$D" fetch origin "+refs/heads/*:refs/remotes/origin/*"; git -C "$D" checkout -f --detach "$REF"
source "$ROOT/ci-tmp/env.sh"; cd "$D"
log "start tests $* at $(git rev-parse HEAD)"
rc=0; nice cargo test --release -j "$J" "$@" > "$X/tests-$N.log" 2>&1 || rc=$?
log "end tests exit $rc: $(grep '^test result' "$X/tests-$N.log" | tr '\n' ' ')"
