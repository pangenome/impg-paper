#!/usr/bin/env bash
# The rule without one piece each, tune regions, graph from FastGA and SYNG
set -euxo pipefail
a=sd=0,edit=2,gapo=4,gape=0.4,clip0=4,clip=0.4,imp=4; s=sd=0,imp=4,skip=3,gapo=0,diag=0
bash sweep.sh impgd without p.rule:$a p.near0:$a,near=0 p.noedit:$a,edit=0,gapo=0,gape=0
bash sweep.sh syng without p.rule:$s,MASK=1,LEFT=0 p.near0:$s,near=0,MASK=1,LEFT=0 p.nomask:$s
D=/moosefs/guarracino/impg-paper/genotype-above-2x/rule/lab; for x in impgd:$a:0 syng:$s:1; do IFS=: read i p m <<< "$x"; MASK=$m TESTS="cmrg-hprc cmrg-5X cmrg-2X cmrg-1X" bash fit.sh run p.alone $i tune ${p//,/ } pair=0 | tail -1; python tune.py $i p.alone $SLURM_CPUS_PER_TASK $D/tables/sweep.p.alone.$i.without.tsv simple2; done
