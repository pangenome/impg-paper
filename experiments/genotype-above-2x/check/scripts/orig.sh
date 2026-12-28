#!/usr/bin/env bash
# original.py for several sets: orig.sh PROCESSES SET...
set -euxo pipefail
D=/moosefs/guarracino/impg-paper/genotype-above-2x/check; export LOCAL=/tmp/above2x.check PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; mkdir -p $LOCAL $D/tables/orig; n=$1; shift
for s in "$@"; do $D/../env/bin/python $D/scripts/original.py "$s" "$n" "$D/tables/orig/$s.tsv"; echo 0 > "$D/done/orig.$s.done"; done
