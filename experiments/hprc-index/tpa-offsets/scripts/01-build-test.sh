#!/usr/bin/env bash
# lambda01 cores 64-127: build impg feat/tpa-record-offsets and run cargo test for impg and tpa. Usage: 01-build-test.sh
set -euxo pipefail
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235; source $Y/scripts/config.sh
W=$Y/ci-tmp/tpaoff; mkdir -p $W/tmp $W/logs
export TMPDIR=$W/tmp
log "build impg $(git -C $W/impg rev-parse HEAD) + worktree diff: $(git -C $W/impg diff --shortstat)"
cd $W/impg; export CARGO_TARGET_DIR=$W/impg/target
taskset -c 64-127 cargo build --release -j 64 2>&1 | tail -3
log "impg cargo test"
taskset -c 64-127 cargo test --release --no-fail-fast -j 64 > $W/logs/impg-test.log 2>&1 || { grep -E "FAILED|panicked" $W/logs/impg-test.log | head -40; exit 1; }
grep -E "^test result" $W/logs/impg-test.log | awk '{p+=$4; f+=$6} END{print "impg tests passed", p, "failed", f}'
log "tpa cargo test"
cd $W/tpa; CARGO_TARGET_DIR=$W/tpa-target taskset -c 64-127 cargo test --release --no-fail-fast -j 64 > $W/logs/tpa-test.log 2>&1 || { grep -E "FAILED|panicked" $W/logs/tpa-test.log; exit 1; }
grep -E "^test result" $W/logs/tpa-test.log | awk '{p+=$4; f+=$6} END{print "tpa tests passed", p, "failed", f}'
log done
