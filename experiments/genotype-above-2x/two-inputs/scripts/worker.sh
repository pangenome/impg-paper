#!/bin/bash
# worker.sh: runs the commands of queue/NAME.sh one after the other in one Slurm job (log in logs/NAME.log, exit code in done/NAME.done), ends after 10 minutes without work or when queue/stop exists
set -uo pipefail
W=/moosefs/guarracino/impg-paper/genotype-above-2x/ideas/two-inputs; cd $W/scripts; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_CACHE_DIR=/tmp/above2x.numba.$USER P=$W/../../env/bin/python CPU=$SLURM_CPUS_PER_TASK; idle=0
while [ $idle -lt 60 ] && [ ! -e $W/queue/stop ]; do
  n=$(for f in $W/queue/*.sh; do b=$(basename $f .sh); [ -e $W/done/$b.done ] || [ -e $W/queue/$b.taken ] || { echo $b; break; }; done)
  if [ -n "$n" ] && [ "$n" != '*' ] && mkdir $W/queue/$n.taken 2> /dev/null; then idle=0; { date; hostname; } > $W/logs/$n.log; bash $W/queue/$n.sh >> $W/logs/$n.log 2>&1; e=$?; date >> $W/logs/$n.log; echo $e > $W/done/$n.done; echo "$(date) $n $e"; else idle=$((idle + 1)); sleep 10; fi
done
echo "$(date) end, idle $idle"
