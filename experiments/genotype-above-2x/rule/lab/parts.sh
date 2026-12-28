#!/usr/bin/env bash
# fits of the fixed rule groups (graph and SYNG) and parts.py: parts.sh GRAPH_INPUT TAG SETTINGS_GRAPH SETTINGS_SYNG   (settings = "name=value name=value")
set -euxo pipefail
i=$1; t=$2
TESTS="cmrg-hprc cmrg-5X cmrg-2X cmrg-1X tile" bash fit.sh run $t $i tune $3
TESTS="cmrg-hprc cmrg-5X cmrg-2X cmrg-1X tile" bash fit.sh run $t syng tune $4
python parts.py $i $t $t /moosefs/guarracino/impg-paper/genotype-above-2x/rule/lab/parts/$i.$t $SLURM_CPUS_PER_TASK
