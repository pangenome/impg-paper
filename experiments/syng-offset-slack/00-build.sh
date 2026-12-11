#!/usr/bin/env bash
# Build impg main (600729c, from GitHub) and the two local branches (from a git bundle made on the laptop, never pushed), each in its own clone.
# Usage: 00-build.sh   (expects $W/impg-offset-slack.bundle with refs feat/syng-seed-offset-slack and diag/syng-seed-offset-slack)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
source $B/ci-tmp/env.sh
export TMPDIR=$W/tmp
for name in main feat diag; do
  R=$W/build/$name
  log "start build $name in $R"
  [ -d $R ] || git clone -q https://github.com/pangenome/impg.git $R
  git -C $R fetch -q origin
  case $name in
    main) ref=$MAIN ;;
    *) git -C $R fetch -q $W/impg-offset-slack.bundle "+refs/heads/$name/syng-seed-offset-slack:refs/heads/$name"; ref=$name ;;
  esac
  git -C $R checkout -q --detach $ref
  git -C $R submodule update -q --init --recursive
  git -C $R status --porcelain --ignore-submodules=none | tee $W/logs/build-$name.status
  [ ! -s $W/logs/build-$name.status ]
  log "$name at $(git -C $R rev-parse HEAD) ($(git -C $R log --oneline -1)), vendor/syng $(git -C $R/vendor/syng rev-parse HEAD)"
  (cd $R && /usr/bin/time -v cargo build --release -j 32) > $W/logs/build-$name.log 2>&1
  grep -E "Elapsed|Maximum resident" $W/logs/build-$name.log
  $R/target/release/impg --version
  log "end build $name"
done
