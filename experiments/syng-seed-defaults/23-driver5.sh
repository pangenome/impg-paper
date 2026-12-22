#!/usr/bin/env bash
# After graph/01-graphs.sh and the build of ADAPT: scores the graphs, then times the adaptive search (4 syncmers, 3 for haplotypes without a homolog) with
# 4, 3 and main in one batch (s10, 2 at a time) and scores it. Usage: setsid nohup 23-driver5.sh > $W/logs/driver5.log 2>&1 &   (writes $W/logs/driver5.done)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
cd $W; rm -f logs/driver5.done; trap 'echo "failed: exit $? at line $LINENO" > logs/driver5.done' ERR
while [ ! -s graph/graphs.done ] && pgrep -f graph/01-graphs.sh > /dev/null; do sleep 10; done
[ "$(cat graph/graphs.done)" = 0 ]
MM=/moosefs/guarracino/tools/dipcall.kit/minimap2
grep -P '\ttile' $S/regions/regions.bed > graph/yeast.bed; cat $CH/regions/bed.*.bed > graph/human.bed
p=(); for s in yeast human; do taskset -c $CORES python3 -I scripts/graph/02-score.py graph/$s graph/$s.bed 24 $MM > tables/graph.$s.tsv 2> logs/graph.$s.log & p+=($!); done; for x in ${p[@]}; do wait $x; done; echo 0 > graph/scores.done
while [ ! -s logs/build.impg-syng-adaptive.done ]; do sleep 10; done
scripts/03-sweep.sh scripts/settings/s10.txt 2 > logs/s10.log 2>&1
[ "$(cat logs/s10.done)" = 0 ]
scripts/07-score.sh > logs/07h.log 2>&1; scripts/18-human-halves.sh; echo 0 > logs/driver5.done
