#!/usr/bin/env bash
# Grid of the corrections on the nine tests, a Slurm array 0-8: run.sh
set -euxo pipefail
G=/moosefs/guarracino/impg-paper/genotype-above-2x; H=$G/copies; T=(sv-hgsvc sv-new sv-hprc cmrg-hgsvc cmrg-new cmrg-hprc cmrg-5X cmrg-2X cmrg-1X); t=${T[$SLURM_ARRAY_TASK_ID]}
hostname; export PATH=$G/env/bin:$PATH PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 NUMBA_CACHE_DIR=/tmp/above2x.copies.numba.$SLURM_JOB_ID; trap 'find /tmp/above2x.copies.numba.'$SLURM_JOB_ID' -delete' EXIT
python $H/grid.py $t $SLURM_CPUS_PER_TASK $H/out/$t.npz
