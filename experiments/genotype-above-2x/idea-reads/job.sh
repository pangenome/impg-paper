#!/usr/bin/env bash
# job.sh NAME CPUS "sbatch options" COMMAND...   octopus01: runs a python script of this folder in a Slurm job, log in logs/NAME.log, exit code in done/NAME.done
set -euo pipefail
G=/moosefs/guarracino/impg-paper/genotype-above-2x; D=$G/ideas/reads; n=$1; c=$2; o=$3; shift 3; rm -f "$D/done/$n.done"; X=$D/run/$n.$(date +%s); mkdir -p "$X"; cp "$D"/scripts/* "$X/"   # a snapshot of the scripts for this job
sbatch --parsable -D /tmp -c "$c" -J "above2x.reads.$n" -t 1-00:00:00 -o "$D/logs/$n.log" $o --wrap "export PYTHONDONTWRITEBYTECODE=1 NUMBA_CACHE_DIR=/tmp/numba.above2x.reads; date '+%F %T %Z'; hostname -s; echo $*; $G/env/bin/python $X/$*; e=\$?; date '+%F %T %Z'; echo \$e > $D/done/$n.done"
