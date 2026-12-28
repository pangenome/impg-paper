#!/usr/bin/env bash
# One-input variants on the tune regions, one fit after the other: sweep.sh INPUT GRID SETTING...   SETTING = TAG:name=value,name=value[,MASK=1][,LEFT=0]   out: lab/tables/sweep.TAG.INPUT.GRID.tsv
set -euo pipefail
D=/moosefs/guarracino/impg-paper/genotype-above-2x/rule/lab; i=$1; g=$2; shift 2
cp $D/../../ideas/reads/scripts/tune.py .
for x in "$@"; do t=${x%%:*}; p=""; m=0; l=1; for k in $(echo "${x#*:}" | tr ',' ' '); do case $k in MASK=*) m=${k#*=};; LEFT=*) l=${k#*=};; *) p="$p $k";; esac; done; echo "[$(date '+%F %T %Z')] $t $i: $p mask $m left $l"
  [ -d "$D/fit/$t/$i/tile" ] && [ -n "${HAVE:-}" ] || MASK=$m TESTS="cmrg-hprc cmrg-5X cmrg-2X cmrg-1X tile" bash fit.sh run $t $i tune $p | tail -1
  LEFT=$l python tune.py $i $t $SLURM_CPUS_PER_TASK $D/tables/sweep.$t.$i.$g.tsv $g; done
