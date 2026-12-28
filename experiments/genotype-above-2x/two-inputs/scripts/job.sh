#!/bin/bash
# job.sh NAME PARTITION CPUS MEM MINUTES COMMAND...: one Slurm job, log in logs/NAME.log, exit code in done/NAME.done. Every NAME is used once.
set -euo pipefail
W=/moosefs/guarracino/impg-paper/genotype-above-2x/ideas/two-inputs; n=$1; p=$2; c=$3; m=$4; t=$5; shift 5
[ ! -e $W/done/$n.done ] || { echo "$n was used, take a new name"; exit 1; }
sbatch --parsable -D $W/scripts -J above2x.two.$n -p $p -N1 -n1 -c $c --mem=$m -t $t -o $W/logs/$n.log --wrap "date; hostname; cd $W/scripts; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_CACHE_DIR=/tmp/above2x.numba.\$USER; $*; e=\$?; date; echo \$e > $W/done/$n.done; exit \$e"
