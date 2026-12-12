#!/usr/bin/env bash
# The branch's new test, the refine and syng_transitive unit tests, the syng query tests, and clippy, in the fix checkout.
# Usage: 05-test.sh [fix|merge]   (checkout to test, default fix)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
source $B/ci-tmp/env.sh
export TMPDIR=$W/tmp
cd $W/${1:-fix}
log "start tests at $(git log --oneline -1)"
CFG=(--config 'profile.release.package.impg.overflow-checks=true')
taskset -c $CORES cargo test --release "${CFG[@]}" -j $THREADS --test test_syng_integration -- --test-threads=1 test_syng_refine test_syng_query 2>&1 | tail -15
taskset -c $CORES cargo test --release "${CFG[@]}" -j $THREADS --lib -- refine syng_transitive 2>&1 | tail -8
taskset -c $CORES cargo test --release "${CFG[@]}" -j $THREADS --test test_refine_approximate 2>&1 | tail -5
taskset -c $CORES cargo clippy --release --all-targets -j $THREADS 2>&1 | awk '/^(warning|error)/ {n++} {print} END {print n + 0, "clippy warnings and errors"}' | tail -30
log "end tests"
