#!/usr/bin/env bash
# Second round of PR checks after the test was rustfmt-formatted (bundle tpafix3.bundle, branch head 0eb434e): rustfmt --check of the
# changed files compared with main d98a430, clippy -D warnings on main and on the branch (main is not clippy-clean, so we compare the
# error locations), the full test suite on the branch. -> $W/logs/11-pr-checks2.*
set -euxo pipefail
source "$(dirname "$0")/config.sh"
source $B/ci-tmp/env.sh
R=$W/build/tpafix; L=$W/logs/11-pr-checks2
log "start 11-pr-checks2 in $R"
git -C $R fetch -q $W/tpafix3.bundle "+refs/heads/fix/tpa-paf-projection:refs/heads/fix3"
for ref in d98a430 fix3; do
  git -C $R checkout -q --detach $ref; git -C $R submodule update -q --init --recursive
  log "$ref at $(git -C $R log --oneline -1)"
  (cd $R && rustfmt --edition 2021 --check src/impg.rs tests/test_tpa_path.rs > $L.fmt.$ref.diff 2>&1) || log "$ref: rustfmt reports diffs"
  log "$ref: rustfmt hunks in src/impg.rs $(grep -c '^Diff in .*src/impg.rs' $L.fmt.$ref.diff), tests/test_tpa_path.rs $(grep -c '^Diff in .*test_tpa_path.rs' $L.fmt.$ref.diff)"
  (cd $R && cargo clippy --release -j 32 --all-targets -- -D warnings > $L.clippy.$ref.log 2>&1) && log "$ref: clippy clean" || log "$ref: clippy errors $(grep -c '^error' $L.clippy.$ref.log)"
  grep -A2 '^error' $L.clippy.$ref.log | grep -- '-->' | sed 's/:[0-9]*:[0-9]*$//' | sort | uniq -c > $L.clippy.$ref.files
done
diff $L.clippy.d98a430.files $L.clippy.fix3.files && log "clippy: same error count per file on main and the branch" || log "clippy: counts per file differ (above)"
log "start full test suite on fix3"
(cd $R && cargo test --release -j 32 > $L.test.log 2>&1) && log "full suite: exit 0" || log "full suite: FAILED"
grep -E '^test result' $L.test.log | awk '{p+=$4; f+=$6; i+=$8; n++} END{print "test binaries", n, "passed", p, "failed", f, "ignored", i}'
grep -E -- '--- FAILED|^test .* FAILED|panicked' $L.test.log | head -20
log "end 11-pr-checks2"
