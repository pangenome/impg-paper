#!/usr/bin/env bash
# Build impg from $S/src/<tree> into $S/target-<tree>, cores 0-31. Usage: build.sh TREE
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/env.sh
S=$CI/partfix
T=$1
echo "$(date -Is) build $T start"
cd $S/$T
CARGO_TARGET_DIR=$S/target-$T taskset -c 0-31 cargo build --release -j 32
echo "$(date -Is) build $T end"
$S/target-$T/release/impg --version
touch $S/logs/build.$T.done
