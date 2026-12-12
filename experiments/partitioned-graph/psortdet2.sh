#!/usr/bin/env bash
# Takes over from psortdet.sh (killed during its 8-thread run): waits for that run, then reruns 32 threads with RSS logged over time, then 1 thread.
set -euxo pipefail
S=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/partfix; cd $S
P8=$1  # PID of the running ppipe.sh for 8 threads
while [ -e /proc/$P8 ]; do sleep 10; done
grep -aE '^(RESULT|MD5|CHECK) psortdet wfmash.none.paf( threads 8|.*)' logs/psortdet.log | tail -3
echo "LINK t8 $(python3 -I linklen.py ppipe-run/psortdet/wfmash.none.paf.t8/out/partitions.gfa | cut -f2-)"
for t in 32 1; do
  ./ppipe.sh psortdet wfmash.none.paf $t t${t}rss
  echo "LINK t${t}rss $(python3 -I linklen.py ppipe-run/psortdet/wfmash.none.paf.t${t}rss/out/partitions.gfa | cut -f2-)"
done
echo "$(date -Is) psortdet2 end"; touch logs/psortdet2.done
