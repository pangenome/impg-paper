#!/usr/bin/env bash
# Launcher: 12-rerun-yeast12.sh build 05 06 on impg 14b4840 (pangenome/impg#430, povu bf2630b: gfa2vcf on mixed sites and
# repeated bubbles) with MALLOC_ARENA_MAX=8, for Fig. 3d and 3e of yeast12nd.
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/hapseeds; SHA=14b48405ed059429c22d5417caf43f56ee7df1d8; S7=${SHA:0:7}
R=/mnt/nvme3n1/guarracino/impg-paper/yeast235
export MALLOC_ARENA_MAX=8
echo "[$(date -Is)] launch0506: impg $SHA, MALLOC_ARENA_MAX=$MALLOC_ARENA_MAX"
bash $W/scripts/12-rerun-yeast12.sh $SHA build 05 06 > $W/logs/0506-a.log 2>&1 && rc=0 || rc=$?; echo $rc > $W/logs/0506-a.exit
echo "MALLOC_ARENA_MAX=$MALLOC_ARENA_MAX (05 and 06 run of launch0506)" >> $R/analysis/yeast12nd/impg_commit.$S7.txt
echo "[$(date -Is)] launch0506: exit $rc"
