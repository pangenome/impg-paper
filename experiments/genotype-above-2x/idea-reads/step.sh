#!/usr/bin/env bash
# step.sh JOBID CPUS NAME COMMAND...   octopus01: runs a script of this folder as a step of a Slurm job of mine that already runs, log in logs/NAME.log, done/NAME.done = "running", then the exit code
set -euo pipefail
D=/moosefs/guarracino/impg-paper/genotype-above-2x/ideas/reads; j=$1; c=$2; n=$3; shift 3; echo running > "$D/done/$n.done"; X=$D/run/$n.$(date +%s); mkdir -p "$X"; cp "$D"/scripts/* "$X/"
setsid nohup srun --jobid="$j" --overlap -N1 -n1 -c "$c" --cpu-bind=none -D /tmp bash -c "export PYTHONDONTWRITEBYTECODE=1 NUMBA_CACHE_DIR=/tmp/numba.above2x.reads; cd $X; PATH=/moosefs/guarracino/impg-paper/genotype-above-2x/env/bin:\$PATH; date '+%F %T %Z'; hostname -s; echo $*; $*; e=\$?; date '+%F %T %Z'; echo \$e > $D/done/$n.done" > "$D/logs/$n.log" 2>&1 < /dev/null &
echo "$n in job $j"
