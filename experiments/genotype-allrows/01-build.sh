#!/usr/bin/env bash
# Build impg at one commit (main or the PR branch) in the genotype-allrows work directory; with TEST=1 also run the
# partition-reader unit test.
# Usage: 01-build.sh COMMIT [TEST]   (lambda01, pinned with taskset by the caller)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
C=$1; TEST=${2:-0}
W=$ROOT/ci-tmp/genotype-allrows
D=$W/impg-${C:0:7}
log "start build impg $C in $D, cores $(taskset -cp $$)"
[ -d "$D" ] || git clone "$IMPG_REPO" "$D"
git -C "$D" fetch origin '+refs/heads/*:refs/remotes/origin/*'
git -C "$D" checkout --detach "$C"
git -C "$D" submodule update --init --recursive
(cd "$D" && cargo build --release -j 32)
if [ "$TEST" = 1 ]; then
  (cd "$D" && cargo test --release -j 32 --lib partition_targets_join_nearby_rows_on_the_first_rows_haplotype)
fi
log "end build: $("$D/target/release/impg" --version), commit $(git -C "$D" rev-parse HEAD)"
