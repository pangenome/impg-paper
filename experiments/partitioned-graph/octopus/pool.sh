#!/usr/bin/env bash
# After bench.sh: build the SGD pool fix (impg 3f6a862, #432) and run it at 32 and 8 threads like the #417 and #424 rows.
set -euxo pipefail
W=/tmp/impg-paper/partbench; cd $W
until [ -e bench.done ]; do sleep 30; done
COMMITS=3f6a862 ./build.sh
RUNS="3f6a862:32:r1 3f6a862:8:r1" ./bench.sh
touch pool.done
