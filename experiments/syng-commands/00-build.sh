#!/usr/bin/env bash
# Build a branch of impg from a git bundle made on the laptop (main $MAIN is $B/ci-tmp/refine-syng/main).
# Usage: 00-build.sh <name> <bundle> <branch>
set -euxo pipefail
source "$(dirname "$0")/config.sh"
source $B/ci-tmp/env.sh
export TMPDIR=$W/tmp
name=$1; R=$W/$name
log "start build $name in $R"
# Start from the refine-syng clone of main $MAIN, with its cargo target, so the build is incremental
[ -d $R ] || cp -a $B/ci-tmp/refine-syng/main $R
git -C $R fetch -q origin
git -C $R fetch -q $2 "+refs/heads/$3:refs/heads/$name"; ref=$name
git -C $R checkout -q --detach $ref
git -C $R submodule update -q --init --recursive
log "$name at $(git -C $R log --oneline -1)"
rc=0; (cd $R && CARGO_TARGET_DIR=$R/target taskset -c $CORES /usr/bin/time -v cargo build --release -j $THREADS) > $W/logs/build-$name.log 2>&1 || rc=$?
grep -E 'Elapsed|Maximum resident|^error|^warning: unused' -A3 $W/logs/build-$name.log | head -60
echo $rc > $W/logs/build-$name.exit
[ $rc -eq 0 ]
$R/target/release/impg --version
log "end build $name"
