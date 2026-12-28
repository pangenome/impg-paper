#!/usr/bin/env bash
# One Slurm job of the idea depth: sub.sh NAME CPUS COMMAND...   writes logs/NAME.log and done/NAME.done (exit code), WAIT=1 waits for it and prints the log, P = partition, DEP = job id that must end first
set -euo pipefail
D=/moosefs/guarracino/impg-paper/genotype-above-2x/ideas/depth; n=$1; c=$2; shift 2; k=$(date +%s%N); rm -f "$D/done/$n.done"
sbatch --parsable ${DEP:+-d afterany:$DEP} -p "${P:-tux}" -J "above2x.depth.$n" -c "$c" --mem "${MEM:-200G}" -t "${TL:-12:00:00}" -o "$D/logs/$n.log" --wrap "cd $D/scripts; export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMBA_CACHE_DIR=/tmp/above2x.numba PATH=$D/../../env/bin:\$PATH; $*; echo \$? $k > $D/done/$n.done"
[ "${WAIT:-0}" = 0 ] || { until grep -q " $k" "$D/done/$n.done" 2>/dev/null; do sleep 2; done; cat "$D/logs/$n.log"; echo "exit $(cat "$D/done/$n.done")"; }
