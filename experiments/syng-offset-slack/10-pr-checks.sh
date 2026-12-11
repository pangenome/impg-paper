#!/usr/bin/env bash
# PR checks for impg branch fix/tpa-paf-projection rebased on main d98a430 (bundle tpafix2.bundle): the new test fails on
# main + test (tmp/test-before-fix) and passes on the branch; cargo fmt --check on main and on the branch (main is not fmt-clean,
# so we compare the two); clippy -D warnings; the full test suite. -> $W/logs/10-pr-checks.*.log
set -euxo pipefail
source "$(dirname "$0")/config.sh"
source $B/ci-tmp/env.sh
R=$W/build/tpafix; L=$W/logs/10-pr-checks
log "start 10-pr-checks in $R"
git -C $R fetch -q origin
git -C $R fetch -q $W/tpafix2.bundle "+refs/heads/fix/tpa-paf-projection:refs/heads/fix2" "+refs/heads/tmp/test-before-fix:refs/heads/before"
for ref in d98a430 before fix2; do
  git -C $R checkout -q --detach $ref; git -C $R submodule update -q --init --recursive
  log "$ref at $(git -C $R log --oneline -1)"
  (cd $R && cargo fmt --all -- --check > $L.fmt.$ref.diff 2>&1) && log "$ref: fmt clean" || log "$ref: fmt diff $(grep -c '^Diff in' $L.fmt.$ref.diff) hunks in $(grep '^Diff in' $L.fmt.$ref.diff | sed 's/ at line.*//' | sort -u | wc -l) files"
  [ $ref = d98a430 ] && continue
  log "start test_tpa_path on $ref"
  (cd $R && cargo test --release -j 32 --test test_tpa_path > $L.tpa_path.$ref.log 2>&1) && log "$ref: test_tpa_path passed" || log "$ref: test_tpa_path FAILED"
  grep -E '^test |test result' $L.tpa_path.$ref.log
done
diff <(grep '^Diff in' $L.fmt.d98a430.diff | sed 's/ at line.*//' | sort | uniq -c) <(grep '^Diff in' $L.fmt.fix2.diff | sed 's/ at line.*//' | sort | uniq -c) || log "fmt hunks per file differ between main and the branch (above)"
log "start clippy -D warnings on fix2"
(cd $R && cargo clippy --release -j 32 --all-targets -- -D warnings > $L.clippy.log 2>&1)
tail -2 $L.clippy.log
log "start full test suite on fix2"
(cd $R && cargo test --release -j 32 > $L.test.log 2>&1) && log "full suite: exit 0" || log "full suite: FAILED"
grep -E '^test result|FAILED|panicked' $L.test.log | awk '/test result/{p+=$4; f+=$6; i+=$8} {print} END{print "total passed", p, "failed", f, "ignored", i}' | tail -40
log "end 10-pr-checks"
