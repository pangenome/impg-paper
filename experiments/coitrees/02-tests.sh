#!/usr/bin/env bash
# Run the coitrees test suite (tests/query.rs, nosimd.rs, iteration.rs and unit tests) in debug and release
# for each worktree given. Usage: 02-tests.sh LABEL RUSTFLAGS_EXTRA WORKTREE...
# Example: 02-tests.sh nosimd "" base branch ; 02-tests.sh avx2 "-C target-feature=+avx2" base branch
set -euxo pipefail
E=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/env.sh; if [ -f "$E" ]; then source "$E"; fi
W=${W:-/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees}
label=$1; extra=$2; shift 2
for wt in "$@"; do
  cd "$W/$wt"
  echo "[$(date -Is)] $label $wt commit=$(git rev-parse --short HEAD) RUSTFLAGS_extra='$extra'"
  for prof in debug release; do
    flag=""; [ "$prof" = release ] && flag="--release"
    echo "[$(date -Is)] start cargo test $label $wt $prof"
    RUSTFLAGS="${RUSTFLAGS:-} $extra" CARGO_TARGET_DIR="$W/target-tests/$label-$wt" cargo test $flag 2>&1 | tee "$W/logs/tests.$label.$wt.$prof.log"
    echo "[$(date -Is)] end cargo test $label $wt $prof: $(grep -E '^test result' "$W/logs/tests.$label.$wt.$prof.log" | awk '{p+=$4; f+=$6} END{print p" passed, "f" failed"}')"
  done
done
