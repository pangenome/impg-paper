#!/usr/bin/env bash
# impg#417 with partition workers sharing the threads (target-psortdet2): wfmash.none single-file at 32 and 8 threads, after rssdiag.sh.
set -euxo pipefail
S=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/partfix; cd $S
until [ -e logs/rssdiag.done ]; do sleep 20; done
for t in 32 8; do
  ./ppipe.sh psortdet2 wfmash.none.paf $t t$t
  echo "LINK t$t $(python3 -I linklen.py ppipe-run/psortdet2/wfmash.none.paf.t$t/out/partitions.gfa | cut -f2-)"
done
echo "$(date -Is) psortdet3 end"; touch logs/psortdet3.done
