#!/usr/bin/env bash
# hold.sh CPUS "sbatch options"   octopus01: one Slurm job that keeps processors for the steps of step.sh, until done/hold.stop has "yes" or the time ends
set -euo pipefail
D=/moosefs/guarracino/impg-paper/genotype-above-2x/ideas/reads; echo no > "$D/done/hold.stop"
sbatch --parsable -D /tmp -c "$1" -J above2x.reads.steps -o "$D/logs/hold.%j.log" $2 --wrap "date '+%F %T %Z'; hostname -s; while [ \"\$(cat $D/done/hold.stop)\" != yes ]; do sleep 5; done; date '+%F %T %Z'"
