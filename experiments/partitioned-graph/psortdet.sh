#!/usr/bin/env bash
# impg pin PR (gfasort deterministic parallel SGD + final whole-graph sort back): lib tests, then wfmash.none single-file at 32, 8, 1 threads.
set -euxo pipefail
S=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/partfix; cd $S
echo "$(date -Is) psortdet start"
./testlib.sh psortdet "" > logs/testlib.psortdet.log 2>&1
grep -E 'test result' logs/testlib.psortdet.log
for t in 32 8 1; do
  ./ppipe.sh psortdet wfmash.none.paf $t t$t
  echo "LINK t$t $(python3 -I linklen.py ppipe-run/psortdet/wfmash.none.paf.t$t/out/partitions.gfa | cut -f2-)"
done
echo "$(date -Is) psortdet end"; touch logs/psortdet.done
