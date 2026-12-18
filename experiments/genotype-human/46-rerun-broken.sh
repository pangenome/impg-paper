#!/usr/bin/env bash
# Rerun the jobs of the first FastGA wave that broke when we overwrote 32-fair.sh in place under the running jobs (2026-12-18 16:06 CET):
# 4 jobs per node ended with "syntax error near unexpected token" after their calls, and the runner's re-read of the changed
# script emptied its failed-jobs list, so 42-fastga-wave2.sh found nothing to rerun. Here: after the wave-2 chain (PID) ends,
# every region dir of TOOL without done goes to fair/broken/TOOL/ (with its steps table and log, and the first run's runner
# log), then 40-fastga-variants.sh TOOL reruns only those jobs (32-fair.sh skips done jobs), same cores and layout.
# Usage (on the tux node): 46-rerun-broken.sh PID TOOL...
set -euxo pipefail
L=/scratch/guarracino/tmp/impg-paper/fair-tux; H=$(hostname -s); P=$1; shift; cd $L/fair
while kill -0 $P 2> /dev/null; do sleep 60; done
for t in "$@"; do
  B=broken/$t; mkdir -p $B; cp logs/$t.$H.log $B/runner.first.log; n=0
  for d in $t/*/; do k=$(basename $d); [ ! -e $d/done ] || continue
    mv $t/$k $B/$k; mv steps/$t.$k.tsv $B/$k.steps.tsv; mv logs/$t/$k.24-39_72-87.log $B/$k.log; echo $k >> $B/keys.txt; n=$((n + 1))
  done
  echo "[$(date -Is)] $t: $n jobs without done moved to $B, rerun" >&2
  bash $L/scripts/40-fastga-variants.sh $t; [ "$(cat logs/$t.$H.done)" = 0 ]
  echo "[$(date -Is)] $t: $(ls $t/*/done | wc -l) done jobs after the rerun" >&2
done
