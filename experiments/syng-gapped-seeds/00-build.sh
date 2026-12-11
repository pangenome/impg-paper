#!/usr/bin/env bash
# Build impg main a37c3ee and the local branch feat/syng-seed-max-skip (git bundle from the laptop, never pushed), starting from a copy of the
# syng-offset-slack main clone; then the branch's syng unit tests. Usage: 00-build.sh   (expects $W/impg-max-skip.bundle)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
source $B/ci-tmp/env.sh
for name in main skip; do
  R=$W/build/$name
  log "start build $name in $R"
  [ -d $R ] || cp -a $SO/build/main $R
  git -C $R fetch -q origin
  case $name in
    main) ref=$(git -C $R rev-parse $MAIN) ;;
    skip) git -C $R fetch -q $W/impg-max-skip.bundle "+refs/heads/feat/syng-seed-max-skip:refs/heads/skip"; ref=skip ;;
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
log "start syng unit tests of skip"
(cd $W/build/skip && cargo test --release -j 32 --lib syng::) > $W/logs/test-skip.log 2>&1
grep -E 'test result|FAILED|panicked|max_skip' $W/logs/test-skip.log
log "end syng unit tests"
