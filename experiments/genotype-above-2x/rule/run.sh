#!/usr/bin/env bash
# Calls of the rule: run.sh TAG REGIONS.txt|all "INPUTS" TEST...   (in a job) out: calls/TAG.TEST.{rule,simple}.INPUT.tsv
set -euxo pipefail
R=/moosefs/guarracino/impg-paper/genotype-above-2x/rule; g=$1; r=$2; i=$3; shift 3; [ "$r" = all ] || export REGIONS=$R/$r; md5sum final/fit final/fit.cpp final/rule.py
for t in "$@"; do python final/rule.py "$t" "$SLURM_CPUS_PER_TASK" "$R/calls/$g.$t" $i; done
