#!/usr/bin/env bash
# Rebuild the 8 chrV POA-score rows with impg 5d53894 (gfasort unchop fix, impg#439), same inputs, scripts (ic, ic2 = f0daaf3),
# povu b9ac5d6 and vcfwave -p 0,19,39,3,39,3 as results/chrV.povu-b9ac5d6-wave.tsv; only impg changes. New root $R, old outputs untouched.
# Usage: rebuild.sh   (on octopus02, detached; needs /moosefs/guarracino/tools/impg-main-5d53894 from seqwish-hang/build-impg.sh on octopus01)
set -euxo pipefail
export TZ=MST7
X=$(cd "$(dirname "$0")" && pwd)
OLD=/scratch/guarracino/tmp/impg-paper/indels/poa-scores; export R=/scratch/guarracino/tmp/impg-paper/indels/poa-scores-5d53894
export IMPGDIR=/moosefs/guarracino/tools/impg-main-5d53894 GRAPH_ONLY=1
SETS="5,4,6,2,24,1 1,4,6,2,26,1 2,4,6,2,26,1 2,4,6,2,24,1 3,4,6,2,26,1 3,4,6,2,24,1 4,4,6,2,24,1 5,4,8,2,24,1"
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $R/chrV; for d in ic ic2 povu-b9ac5d6; do [ -e $R/$d ] || ln -s $OLD/$d $R/$d; done; [ -e $R/chrV/in ] || ln -s $OLD/chrV/in $R/chrV/in
n=0; until [ -s $IMPGDIR/BUILD.txt ]; do n=$((n+1)); [ $n -le 120 ] || { log "no impg build after 120 min"; exit 1; }; sleep 60; done
grep -q '^impg 5d53894' $IMPGDIR/BUILD.txt || { log "wrong build: $(cat $IMPGDIR/BUILD.txt)"; exit 1; }
log "start rebuild.sh: impg $(cat $IMPGDIR/BUILD.txt), root $R, settings $SETS"
run4() { local job=$1; shift; local pids=""; for S in "$@"; do $job "$S" & pids="$pids $!"; done; for p in $pids; do wait $p; done; }
g() { bash $X/run.sh "$1" chrV 12 > $R/run.chrV.${1//,/_}.log 2>&1; }
v() { VCFWAVE_OPTS="-p 0,19,39,3,39,3" TAG=wave T=12 bash $X/vcf-povu.sh b9ac5d6 ic2 chrV "$1" > $R/vcf-wave.chrV.${1//,/_}.log 2>&1; }
set -- $SETS
run4 g $1 $2 $3 $4; run4 g $5 $6 $7 $8
for S in $SETS; do log "graph $S: $(tail -1 $R/chrV/${S//,/_}/graph.tsv)"; done
run4 v $1 $2 $3 $4; run4 v $5 $6 $7 $8
SUB=povu-b9ac5d6-wave python3 $X/table.py $R/chrV $SETS > $R/chrV.impg-5d53894.tsv
cat $R/chrV.impg-5d53894.tsv >&2
log "end rebuild.sh"
