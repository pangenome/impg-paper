#!/usr/bin/env bash
# Calls of one rule of the idea depth on one test: run.sh RULE INPUT TEST PROCESSES   RULE = points (best) or nodes, INPUT = impgd (FastGA), impgw (wfmash) or syng. Out: calls/RULE.INPUT.TEST.tsv
# On the cluster: MEM=300G bash sub.sh NAME 48 "bash run.sh points impgd cmrg-5X 46"
set -euxo pipefail
D=/moosefs/guarracino/impg-paper/genotype-above-2x/ideas/depth; rule=$1; i=$2; t=$3; n=$4; cd "$D/scripts"
if [ "$rule" = points ]; then
  python reads.py "$([ "$i" = syng ] && echo syngk || echo "$i")" "$n" "$t" > "$D/logs/run.reads.$i.$t.tsv"   # read tables, regions that are done are left out
  [ "$i" = syng ] || python lost.py "$i" "$t" "$n"
fi
python depth.py "$rule" "$i" "$t" "$n" > "$D/calls/$rule.$i.$t.tsv.tmp"; mv "$D/calls/$rule.$i.$t.tsv.tmp" "$D/calls/$rule.$i.$t.tsv"
