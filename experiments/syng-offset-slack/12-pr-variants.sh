#!/usr/bin/env bash
# The canonical-first ranking (branch fix/tpa-paf-projection, 0eb434e) fails 2 of 4 tests in tests/test_dedup_order.rs. Full suites with
# --no-fail-fast on main d98a430, the branch (fix3) and the scan-only variant (tmp/scan-only: projection fix and its test, no ranking change),
# -> $W/logs/12-*
set -euxo pipefail
source "$(dirname "$0")/config.sh"
source $B/ci-tmp/env.sh
R=$W/build/tpafix; L=$W/logs/12-pr-variants
log "start 12-pr-variants"
git -C $R fetch -q $W/tpafix4.bundle "+refs/heads/tmp/scan-only:refs/heads/scan"
for ref in d98a430 fix3 scan; do
  git -C $R checkout -q --detach $ref; git -C $R submodule update -q --init --recursive
  log "start full suite on $ref ($(git -C $R log --oneline -1))"
  (cd $R && cargo test --release -j 32 --no-fail-fast > $L.test.$ref.log 2>&1) && log "$ref: exit 0" || log "$ref: some tests FAILED"
  grep -E '^test result' $L.test.$ref.log | awk -v r=$ref '{p+=$4; f+=$6; i+=$8; n++} END{print r, "test binaries", n, "passed", p, "failed", f, "ignored", i}'
  grep -E '^test .* FAILED' $L.test.$ref.log | sort -u || log "$ref: no failed test"
done
log "end 12-pr-variants"
