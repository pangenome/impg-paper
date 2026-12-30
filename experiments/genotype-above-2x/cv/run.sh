#!/usr/bin/env bash
# Grid of the constants on the four CMRG depths, a Slurm array of 9 costs x 4 tests: run.sh setup | run.sh job
set -euxo pipefail
G=/moosefs/guarracino/impg-paper/genotype-above-2x; H=$G/cv; mode=$1
C=("2 4 0.4 4" "1 4 0.4 4" "3 4 0.4 4" "2 2 0.4 4" "2 6 0.4 4" "2 4 0.2 4" "2 4 0.8 4" "2 4 0.4 2" "2 4 0.4 6"); T=(cmrg-1X cmrg-2X cmrg-5X cmrg-hprc)
case $mode in
setup)
  mkdir -p $H/out $H/logs
  python3 - $G/rule/scripts/final/fit.cpp $H/fit.cpp <<'P'
import sys
s = open(sys.argv[1]).read()
for a, b in (('const double MISMATCH = 2, OPEN = 4, BASE = 0.4, ABSENT = 3;', 'static double cost(int i) { char* q = getenv("FIT_COSTS"); double v = 0; if (!q) abort(); for (; i >= 0; i--) v = strtod(q, &q); return v; }\nconst double MISMATCH = cost(0), OPEN = cost(1), BASE = cost(2), ABSENT = 3;'), ('const double MISS = exp(-4.);', 'const double MISS = exp(-cost(3));')): assert s.count(a) == 1; s = s.replace(a, b)
open(sys.argv[2], 'w').write(s)
P
  g++ -O3 -march=x86-64-v3 -std=c++17 -static -o $H/fit $H/fit.cpp;;
job)
  i=$SLURM_ARRAY_TASK_ID; c=${C[$((i / 4))]} t=${T[$((i % 4))]}; hostname; export PATH=$G/env/bin:$PATH PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 NUMBA_CACHE_DIR=/tmp/above2x.cv.numba.$SLURM_JOB_ID; trap 'find /tmp/above2x.cv.numba.'$SLURM_JOB_ID' -delete' EXIT
  python $H/grid.py $t $SLURM_CPUS_PER_TASK $c $H/out/$t.$(echo $c | tr ' ' _).npz;;
esac
