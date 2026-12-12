#!/usr/bin/env bash
# Build impg main ($MAIN, from GitHub) as base, and main + the branch feat/refine-syng (from a git bundle made on the laptop) as fix.
# Usage: 00-build.sh <base|fix>   (fix expects $W/impg-refine-syng.bundle with refs/heads/feat/refine-syng)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
source $B/ci-tmp/env.sh
export TMPDIR=$W/tmp
name=$1; R=$W/$name
log "start build $name in $R"
[ -d $R ] || git clone -q https://github.com/pangenome/impg.git $R
git -C $R fetch -q origin
case $name in
  base) ref=$MAIN ;;
  fix) git -C $R fetch -q $W/impg-refine-syng.bundle "+refs/heads/feat/refine-syng:refs/heads/fix"; ref=fix ;;
esac
git -C $R checkout -q --detach $ref
git -C $R submodule update -q --init --recursive
log "$name at $(git -C $R log --oneline -1), vendor/syng $(git -C $R/vendor/syng rev-parse HEAD)"
rc=0; (cd $R && CARGO_TARGET_DIR=$R/target taskset -c $CORES /usr/bin/time -v cargo build --release -j $THREADS) > $W/logs/build-$name.log 2>&1 || rc=$?
awk '/Elapsed|Maximum resident|^error/' $W/logs/build-$name.log
echo $rc > $W/logs/build-$name.exit
[ $rc -eq 0 ]
$R/target/release/impg --version
log "end build $name"
