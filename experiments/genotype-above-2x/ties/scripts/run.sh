#!/usr/bin/env bash
# Runs one python script of ideas/ties in a Slurm job, log in logs/NAME.log, exit code in done/NAME.done
# Usage: run.sh NAME CPUS "SBATCH OPTIONS" SCRIPT [ARGS...]
set -euo pipefail
D=/moosefs/guarracino/impg-paper/genotype-above-2x/ideas/ties
if [ "$1" = job ]; then
  N=$2; shift 2; export NUMBA_CACHE_DIR=/tmp/ties.numba.$SLURM_JOB_ID OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
  echo "start $(date '+%F %T %Z') $(hostname) $*"; E=0; "$D/../../env/bin/python" "$D/scripts/$1" "${@:2}" || E=$?; echo "end $(date '+%F %T %Z') exit $E"; rm -rf "$NUMBA_CACHE_DIR"; echo $E > "$D/done/$N.done"
else
  N=$1; C=$2; P=$3; shift 3; rm -f "$D/done/$N.done"; sbatch --parsable -J "above2x.ties.$N" $P -c "$C" -o "$D/logs/$N.log" "$D/scripts/run.sh" job "$N" "$@"
fi
