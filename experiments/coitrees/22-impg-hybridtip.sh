#!/usr/bin/env bash
# impg A/B after the push: impg main 4c02c5c against main with [patch.crates-io] coitrees = fork rev REV,
# 5 paired runs (index + 5 queries) on yeast50 (tuned) and yeast11 (holdout). Waits for 21-index-order.done
# before building, so the build and the two campaigns do not overlap. Usage: 22-impg-hybridtip.sh REV
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees
rev=$1
rm -f "$W/logs/22-impg-hybridtip.done"
t=0; until [ -f "$W/logs/21-index-order.done" ]; do sleep 30; t=$((t + 30)); [ "$t" -lt 14400 ] || { echo "timeout waiting for 21-index-order"; exit 1; }; done
CARGO_BUILD_JOBS=32 bash "$W/scripts/06-build-impg.sh" hybridtip "rev:$rev" > "$W/logs/06-build-impg.hybridtip.log" 2>&1
grep -A2 'coitrees v0.4.0' "$W/logs/06-build-impg.hybridtip.log" | head -3
TAG=-hybridtip bash "$W/scripts/07-impg-bench.sh" yeast50 5 16 main hybridtip > "$W/logs/07-impg.yeast50-hybridtip.log" 2>&1
TAG=-hybridtip bash "$W/scripts/07-impg-bench.sh" yeast11 5 16 main hybridtip > "$W/logs/07-impg.yeast11-hybridtip.log" 2>&1
for d in yeast50 yeast11; do python3 "$W/scripts/09-summarize-impg.py" "$W/bench-impg/$d-hybridtip/results.tsv" main > "$W/bench-impg/$d-hybridtip/summary.tsv"; done
echo "[$(date -Is)] end 22-impg-hybridtip"
touch "$W/logs/22-impg-hybridtip.done"
