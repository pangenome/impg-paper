#!/usr/bin/env bash
# Run after 15-variants (coitrees benches), 16-impg-variants (impg builds) and 13-simd finish, one at a time:
# 1. AVX2 paired bench (AVXCOITree base vs candidate), 2. impg paired bench with every build, yeast11 and yeast50.
# Waits on done files, at most 6 h each, and fails if one does not appear.
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees
rm -f "$W/logs/17-queue.done"
for f in logs/15-variants.done logs/16-impg-variants.done logs/13-simd.done; do
  t=0; until [ -f "$W/$f" ]; do sleep 30; t=$((t + 30)); [ "$t" -lt 21600 ] || { echo "timeout waiting for $f"; exit 1; }; done
  echo "[$(date -Is)] found $f"
done
bash "$W/scripts/08-coitrees-bench.sh" "$W/hb-avx2-simd" avx2-simd simd 5 1000000 "100000 1000000 10000000" "unit qm" > "$W/logs/08-bench.avx2-simd.log" 2>&1
python3 "$W/scripts/11-summarize-coitrees.py" "$W/bench-coitrees/avx2-simd.tsv" > "$W/bench-coitrees/avx2-simd.summary.tsv"
B="main fork fused holdone nopreorder hybrid orderlist hybrid-orderlist"
TAG=-variants bash "$W/scripts/07-impg-bench.sh" yeast11 5 16 $B > "$W/logs/07-impg.yeast11-variants.log" 2>&1
TAG=-variants bash "$W/scripts/07-impg-bench.sh" yeast50 5 16 $B > "$W/logs/07-impg.yeast50-variants.log" 2>&1
for d in yeast11 yeast50; do python3 "$W/scripts/09-summarize-impg.py" "$W/bench-impg/$d-variants/results.tsv" main > "$W/bench-impg/$d-variants/summary.tsv"; done
echo "[$(date -Is)] end 17-queue"
touch "$W/logs/17-queue.done"
