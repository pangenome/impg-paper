#!/usr/bin/env bash
# Run the library unit tests of tree TREE matching FILTER. Usage: testlib.sh TREE FILTER
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/env.sh
S=$CI/partfix
cd $S/$1
echo "$(date -Is) testlib $* start"
rc=0
CARGO_TARGET_DIR=$S/target-$1 taskset -c 0-31 cargo test --release -j 32 --lib -- $2 2>&1 || rc=$?
echo "$(date -Is) testlib $* end exit $rc"
echo $rc > $S/logs/testlib.$1.exit
