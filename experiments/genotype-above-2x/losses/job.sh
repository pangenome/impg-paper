#!/usr/bin/env bash
# One Slurm job of the part losses: job.sh NAME CPUS "SBATCH OPTIONS" COMMAND...   log in logs/NAME.log, exit code in done/NAME.done, the job works on a copy of scripts/ made now
set -euo pipefail
R=/moosefs/guarracino/impg-paper/genotype-above-2x/losses; n=$1; c=$2; o=$3; shift 3; X=$R/run/$n.$(date +%s); mkdir -p "$X"; cp -r "$R"/scripts/* "$X/"; echo running > "$R/done/$n.done"
sbatch --parsable -J "above2x.losses.$n" -D "$X" -c "$c" -t 1-00:00:00 -o "$R/logs/$n.log" $o --wrap "export PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMBA_CACHE_DIR=/tmp/above2x.losses.numba PATH=$R/../env/bin:\$PATH; mkdir -p /scratch/guarracino/tmp/impg-paper/above2x; echo start \$(date '+%F %T %Z') \$(hostname -s); $*; e=\$?; echo end \$(date '+%F %T %Z') exit \$e; echo \$e > $R/done/$n.done"
