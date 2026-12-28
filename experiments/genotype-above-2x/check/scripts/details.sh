#!/usr/bin/env bash
# the rule without one of its unwritten details at a time, four CMRG depths
set -euxo pipefail
D=/moosefs/guarracino/impg-paper/genotype-above-2x/check; export LOCAL=/tmp/above2x.check PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PATH=$D/../env/bin:$PATH; cd $D/scripts
for d in broken first merge likely round kept coded near; do python mine3.py cmrg-hprc 90 $D/calls no-$d; done; echo 0 > $D/done/details.done
