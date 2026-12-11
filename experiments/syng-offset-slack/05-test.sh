#!/usr/bin/env bash
# syng unit tests of the feat branch at the commit in $W/test.bundle (its unit test changed after the sweep; the sweep binary differs only in test code).
set -euxo pipefail
source "$(dirname "$0")/config.sh"
source $B/ci-tmp/env.sh
export TMPDIR=$W/tmp
[ -d $W/build/test ] || cp -a $W/build/feat $W/build/test
cd $W/build/test
git fetch -q $W/test.bundle +refs/heads/feat/syng-seed-offset-slack:refs/heads/feat
git checkout -q --detach feat
log "start syng tests at $(git log --oneline -1)"
cargo test --release -j 32 --lib syng:: 2>&1 | tee $W/logs/test-feat.log | grep -E 'test result|FAILED|panicked|walk_seed_offset'
log "end syng tests"
