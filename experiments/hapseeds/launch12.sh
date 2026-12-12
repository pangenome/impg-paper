#!/usr/bin/env bash
# Launcher: 12-rerun-yeast12.sh build align, then 13-sharing.sh and 12-rerun-yeast12.sh index 07 eval 05 in parallel
set -uxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/hapseeds; SHA=e1aad216c196f501550687e2d99e2db5e39d8d88
bash $W/scripts/12-rerun-yeast12.sh $SHA build align > $W/logs/12-a.log 2>&1; echo $? > $W/logs/12-a.exit
[ "$(cat $W/logs/12-a.exit)" = 0 ] || exit 1
(bash $W/scripts/13-sharing.sh $SHA $W/rerun12-gs-src > $W/logs/13.log 2>&1; echo $? > $W/logs/13.exit) &
bash $W/scripts/12-rerun-yeast12.sh $SHA index 07 eval 05 > $W/logs/12-b.log 2>&1; echo $? > $W/logs/12-b.exit
wait
