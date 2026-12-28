#!/usr/bin/env bash
# the rule with all details on the two tests groups of the HGSVC panels
set -euxo pipefail
D=/moosefs/guarracino/impg-paper/genotype-above-2x/check; export LOCAL=/tmp/above2x.check PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PATH=$D/../env/bin:$PATH; cd $D/scripts
for g in cmrg-hgsvc sv-hgsvc; do python mine3.py $g 90 $D/calls full; echo 0 > $D/done/rest.$g.done; done
