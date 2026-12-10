#!/usr/bin/env bash
# Build impg 4c02c5c against each coitrees variant (clean worktree w-V at imp-V, version 0.4.0, no accessor).
# Usage: 16-impg-variants.sh VARIANT...   Output: $W/impg-V, logs/06-build-impg.V.log, logs/16-impg-variants.done
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees
rm -f "$W/logs/16-impg-variants.done"
for v in "$@"; do
  [ -d "$W/w-$v" ] || git -C "$W/repo" worktree add -q --detach "$W/w-$v" "imp-$v"
  echo "w-$v at $(git -C "$W/w-$v" rev-parse --short HEAD), status: $(git -C "$W/w-$v" status --short | wc -l) changed files"
  CARGO_BUILD_JOBS=8 bash "$W/scripts/06-build-impg.sh" "$v" "$W/w-$v" > "$W/logs/06-build-impg.$v.log" 2>&1
  grep -A1 'coitrees v0.4.0' "$W/logs/06-build-impg.$v.log" | head -2
done
echo "[$(date -Is)] end 16-impg-variants"
touch "$W/logs/16-impg-variants.done"
