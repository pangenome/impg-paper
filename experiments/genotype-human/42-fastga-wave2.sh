#!/usr/bin/env bash
# Second wave of FastGA variants on a tux node, after the first (40-fastga-variants.sh FIRST) ends:
# 1. the 4 jobs of FIRST that broke when we overwrote 32-fair.sh under the running jobs (2026-12-18 16:06 CET, "syntax error near
#    unexpected token" at the end of the job, after the calls) are moved to fair/broken/FIRST/ and rerun by 32-fair.sh (it skips done jobs);
# 2. then each NEXT tool with 40-fastga-variants.sh. Scripts are now replaced by rename only, never in place.
# Usage (on the tux node): 42-fastga-wave2.sh FIRST NEXT...
set -euxo pipefail
L=/scratch/guarracino/tmp/impg-paper/fair-tux; H=$(hostname -s); F=$1; shift; cd $L
until [ -s fair/logs/$F.$H.done ]; do sleep 60; done
FL=fair/logs/$F.24-39_72-87.failed.tsv; mkdir -p fair/broken/$F; cp $FL fair/broken/$F/failed.tsv
cut -f1 $FL | while read -r k; do mv fair/$F/$k fair/broken/$F/$k; mv fair/steps/$F.$k.tsv fair/broken/$F/$k.steps.tsv; mv fair/logs/$F/$k.24-39_72-87.log fair/broken/$F/$k.log; done
echo "[$(date -Is)] rerun $(wc -l < $FL) broken jobs of $F" >&2
bash scripts/40-fastga-variants.sh $F; [ "$(cat fair/logs/$F.$H.done)" = 0 ]
for t in "$@"; do bash scripts/40-fastga-variants.sh $t; done
