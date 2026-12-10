#!/usr/bin/env bash
# impg index tree order: reproduce (test fails on 4c02c5c + test), fix (test passes), build the fix,
# then 5 paired runs main vs fix on yeast50 (tuned) and yeast11 (holdout) after 20-final.sh finishes.
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees
source "$W/../env.sh"
rm -f "$W/logs/21-index-order.done"
T=serialized_index_writes_trees_in_target_id_order
for name in testonly fix; do
  d=$W/impg-$name; rm -rf "$d"; cp -a "$W/impg-src" "$d"
  f=$W/scripts/test-only.diff; [ "$name" = fix ] && f=$W/scripts/fix-full.diff
  git -C "$d" apply "$f"; git -C "$d" diff --stat
  echo "[$(date -Is)] cargo test $T on $name"
  rc=0; (cd "$d" && cargo test -j 32 --release --lib "$T" 2>&1) > "$W/logs/21-test.$name.log" || rc=$?
  grep -E "^test |test result|panicked|assert" "$W/logs/21-test.$name.log" | head -20
  echo "$name: cargo test exit $rc"
done
(cd "$W/impg-fix" && cargo test -j 32 --release --lib serialized_index 2>&1) > "$W/logs/21-test.fix-all-serialized.log"
grep -E "^test |test result" "$W/logs/21-test.fix-all-serialized.log"
(cd "$W/impg-fix" && cargo build -j 32 --release 2>&1 | tail -2)
t=0; until [ -f "$W/logs/20-final.done" ]; do sleep 30; t=$((t + 30)); [ "$t" -lt 14400 ] || { echo "timeout waiting for 20-final"; exit 1; }; done
TAG=-order bash "$W/scripts/07-impg-bench.sh" yeast50 5 16 main fix > "$W/logs/07-impg.yeast50-order.log" 2>&1
TAG=-order bash "$W/scripts/07-impg-bench.sh" yeast11 5 16 main fix > "$W/logs/07-impg.yeast11-order.log" 2>&1
for d in yeast50 yeast11; do python3 "$W/scripts/09-summarize-impg.py" "$W/bench-impg/$d-order/results.tsv" main > "$W/bench-impg/$d-order/summary.tsv"; done
echo "[$(date -Is)] end 21-index-order"
touch "$W/logs/21-index-order.done"
