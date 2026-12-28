#!/usr/bin/env bash
# group sv-hprc in two parts: the region with most repeats alone with many threads, then the other 264, then one file per test and input
set -euxo pipefail
D=/moosefs/guarracino/impg-paper/genotype-above-2x/check; export LOCAL=/tmp/above2x.check PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PATH=$D/../env/bin:$PATH; cd $D/scripts; mkdir -p $D/calls/one $D/calls/others
echo chr19_36095680_36409928 > $D/tmp/one.txt; ls $D/../feat/impgd/sv-hprc | sed -n 's/\.npz$//p' | grep '^chr' | grep -v -x -f $D/tmp/one.txt > $D/tmp/others.txt; wc -l $D/tmp/others.txt
REGIONS=$D/tmp/one.txt python mine3.py sv-hprc 1 $D/calls/one full; REGIONS=$D/tmp/others.txt python mine3.py sv-hprc 80 $D/calls/others full
for f in $D/calls/one/full.sv-*.tsv; do n=$(basename $f); (head -1 $f; (tail -n +2 $f; tail -n +2 $D/calls/others/$n) | sort) > $D/calls/$n; wc -l $D/calls/$n; done; echo 0 > $D/done/split.done
