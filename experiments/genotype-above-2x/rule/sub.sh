#!/usr/bin/env bash
# One Slurm job of the part rule: sub.sh NAME CPUS "SBATCH OPTIONS" COMMAND...   log in logs/NAME.log, exit code in done/NAME.done ("running" before the end), the job works on a copy of scripts/ made now
set -euo pipefail
R=/moosefs/guarracino/impg-paper/genotype-above-2x/rule; n=$1; c=$2; o=$3; shift 3; echo running > "$R/done/$n.done"; X=$R/run/$n.$(date +%s); mkdir -p "$X"; cp -r "$R"/scripts/* "$X/"
sbatch --parsable -J "above2x.rule.$n" -D "$X" -c "$c" -t 1-00:00:00 -o "$R/logs/$n.log" $o --wrap "export PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMBA_CACHE_DIR=/tmp/above2x.rule.numba PATH=$R/../env/bin:\$PATH; echo start \$(date '+%F %T %Z') \$(hostname -s); $*; e=\$?; echo end \$(date '+%F %T %Z') exit \$e; echo \$e > $R/done/$n.done"
