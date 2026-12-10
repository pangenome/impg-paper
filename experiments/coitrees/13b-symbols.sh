#!/usr/bin/env bash
# Count SIMD tree symbols in the debug query test binaries, proof that the AVX2 build compiled avx.rs into
# the tests and the aarch64 build compiled neon.rs. Usage: 13b-symbols.sh
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees
for wt in base simd; do
  for spec in "avx2-$wt/debug/deps:AVXCOITree" "neon-$wt/aarch64-unknown-linux-musl/debug/deps:NeonCOITree" "nosimd-$wt/debug/deps:AVXCOITree" "nosimd-$wt/debug/deps:NeonCOITree"; do
    dir=$W/target-tests/${spec%%:*}; sym=${spec##*:}
    [ -d "$dir" ] || { echo "$dir missing"; continue; }
    bin=$(find "$dir" -maxdepth 1 -name 'query-*' -type f -perm -u+x)
    echo -e "$wt\t${spec%%/*}\t$sym\t$(nm -C $bin | grep -c "$sym" || [ $? = 1 ])\t$(file -b $bin | cut -d, -f1-2)"
  done
done
