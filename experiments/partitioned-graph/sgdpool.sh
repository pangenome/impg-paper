#!/usr/bin/env bash
# SGD thread pool fix (branch fix/sgd-thread-pool) on lambda01: lib tests, then wfmash.none single-file with --deterministic at 32, 8 and 1 threads.
set -euxo pipefail
S=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/partfix; cd $S
echo "$(date -Is) sgdpool start"
./testlib.sh sgdpool "" > logs/testlib.sgdpool.log 2>&1
grep -E 'test result' logs/testlib.sgdpool.log
[ "$(cat logs/testlib.sgdpool.exit)" = 0 ] || { echo "LIBTESTS FAILED"; exit 1; }
for t in 32 8 1; do
  ./ppipe.sh sgdpool wfmash.none.paf $t t$t
  echo "LINK t$t $(python3 -I linklen.py ppipe-run/sgdpool/wfmash.none.paf.t$t/out/partitions.gfa | cut -f2-)"
done
echo "$(date -Is) sgdpool end"; touch logs/sgdpool.done
