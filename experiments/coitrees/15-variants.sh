#!/usr/bin/env bash
# Improvement variants of nosimd veb_order (variants.py, one commit each on top of 475a7ca):
# import the commits, build the harness (base 05a282d vs variant), run the property check (all variants in
# parallel), then the paired benchmark and the phase profile (one variant at a time, so timings do not overlap).
# Usage: 15-variants.sh VARIANT...   Output: bench-coitrees/nosimd-V.tsv, phase/V.tsv, logs/prop.nosimd-V.*, logs/15-variants.done
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees
rm -f "$W/logs/15-variants.done"
vs=("$@")
cd "$W/repo"
for v in "${vs[@]}"; do
  if ! git rev-parse -q --verify "imp-$v" > /dev/null; then
    git branch "imp-$v" 475a7ca
    git worktree add -q --detach "$W/tmp-am-$v" "imp-$v"
    git -C "$W/tmp-am-$v" am -q --committer-date-is-author-date "$W"/scripts/variant-patches/$v/*.patch
    git branch -f "imp-$v" "$(git -C "$W/tmp-am-$v" rev-parse HEAD)"
    git worktree remove "$W/tmp-am-$v"
  fi
  echo "variant $v = $(git rev-parse --short "imp-$v") $(git log -1 --format=%s "imp-$v")"
  [ -d "$W/h-$v" ] || bash "$W/scripts/03-make-variant.sh" "$v" "imp-$v"
  CARGO_BUILD_JOBS=16 bash "$W/scripts/04-build-harness.sh" "$v" nosimd "" > "$W/logs/04-build.nosimd-$v.log" 2>&1
done
echo "[$(date -Is)] start property checks"
pids=()
for v in "${vs[@]}"; do
  bash "$W/scripts/05-prop.sh" "$W/hb-nosimd-$v" "nosimd-$v" > "$W/logs/05-prop.nosimd-$v.log" 2>&1 &
  pids+=($!)
done
rc=0; for p in "${pids[@]}"; do wait "$p" || rc=1; done
for v in "${vs[@]}"; do tail -n 1 "$W/logs/prop.nosimd-$v.release.log" "$W/logs/prop.nosimd-$v.debug.log"; done
[ "$rc" = 0 ] || { echo "a property check failed"; exit 1; }
echo "[$(date -Is)] start benchmarks"
for v in "${vs[@]}"; do
  bash "$W/scripts/08-coitrees-bench.sh" "$W/hb-nosimd-$v" "nosimd-$v" basic 5 1000000 "100000 1000000 10000000" "unit qm" > "$W/logs/08-bench.nosimd-$v.log" 2>&1
  python3 "$W/scripts/11-summarize-coitrees.py" "$W/bench-coitrees/nosimd-$v.tsv" > "$W/bench-coitrees/nosimd-$v.summary.tsv"
  bash "$W/scripts/12-phase-profile.sh" "$v" "imp-$v" 3 "1000000 10000000" "unit qm" > "$W/logs/12-phase.$v.log" 2>&1
done
echo "[$(date -Is)] end 15-variants"
touch "$W/logs/15-variants.done"
