#!/usr/bin/env bash
# Launcher: 12-rerun-yeast12.sh 08 (genotype) on impg 34be92a with MALLOC_ARENA_MAX=8, for Supp. Fig. S1 of yeast12nd.
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/hapseeds; SHA=34be92a6008071db0c1057fd4a824b5016f11ac4; S7=${SHA:0:7}
R=/mnt/nvme3n1/guarracino/impg-paper/yeast235
export MALLOC_ARENA_MAX=8
echo "[$(date -Is)] launch08: impg $SHA, MALLOC_ARENA_MAX=$MALLOC_ARENA_MAX"
bash $W/scripts/12-rerun-yeast12.sh $SHA 08 > $W/logs/08-a.log 2>&1 && rc=0 || rc=$?; echo $rc > $W/logs/08-a.exit
echo "MALLOC_ARENA_MAX=$MALLOC_ARENA_MAX (08 run of launch08)" >> $R/analysis/yeast12nd/impg_commit.$S7.txt
echo "[$(date -Is)] launch08: 08 exit $rc"
