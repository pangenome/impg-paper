#!/usr/bin/env bash
# Clean rerun of the index-order A/B (main vs fix), after 22-impg-hybridtip.sh: the first run overlapped an impg build.
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees
rm -f "$W/logs/23-order-clean.done"
t=0; until [ -f "$W/logs/22-impg-hybridtip.done" ]; do sleep 30; t=$((t + 30)); [ "$t" -lt 14400 ] || { echo "timeout waiting for 22"; exit 1; }; done
TAG=-order-clean bash "$W/scripts/07-impg-bench.sh" yeast50 5 16 main fix > "$W/logs/07-impg.yeast50-order-clean.log" 2>&1
TAG=-order-clean bash "$W/scripts/07-impg-bench.sh" yeast11 5 16 main fix > "$W/logs/07-impg.yeast11-order-clean.log" 2>&1
for d in yeast50 yeast11; do python3 "$W/scripts/09-summarize-impg.py" "$W/bench-impg/$d-order-clean/results.tsv" main > "$W/bench-impg/$d-order-clean/summary.tsv"; done
echo "[$(date -Is)] end 23-order-clean"
touch "$W/logs/23-order-clean.done"
