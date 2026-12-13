#!/usr/bin/env bash
# chrIV holdout of the POA-score choice (experiments/poa-scores/README.md) with impg 14b4840 + the fixed seqwish
# (pangenome/seqwish#154): graphs of 5,4,6,2,24,1 and 2,4,6,2,24,1 (run.sh, GRAPH_ONLY, 8 threads, both at once), then the
# VCF stage (vcf-povu.sh, povu b9ac5d6, scripts ic2, vcfwave -p 0,19,39,3,39,3, TAG=wave, 16 threads, both at once), then table.py.
# Usage: holdout.sh   (on octopus02; scripts copied to $X: run.sh, vcf-povu.sh, table.py from experiments/poa-scores)
set -euxo pipefail
export TZ=MST7
X=${X:-/scratch/guarracino/tmp/impg-paper/seqwish-hang/scripts}
R=/scratch/guarracino/tmp/impg-paper/indels/poa-scores
export IMPGDIR=${IMPGDIR:-/moosefs/guarracino/tools/impg-14b4840-swfix} GRAPH_ONLY=1
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
SETS="5,4,6,2,24,1 2,4,6,2,24,1"
log "start holdout.sh: impg $IMPGDIR ($(cat $IMPGDIR/BUILD.txt)), settings $SETS"
pids=""; for S in $SETS; do bash $X/run.sh $S chrIV 8 > $R/run.chrIV.${S//,/_}.swfix.log 2>&1 & pids="$pids $!"; done
for p in $pids; do wait $p; done
for S in $SETS; do log "graph $S: $(tail -1 $R/chrIV/${S//,/_}/graph.tsv)"; done
pids=""; for S in $SETS; do VCFWAVE_OPTS="-p 0,19,39,3,39,3" TAG=wave T=16 bash $X/vcf-povu.sh b9ac5d6 ic2 chrIV $S > $R/vcf-wave.chrIV.${S//,/_}.swfix.log 2>&1 & pids="$pids $!"; done
for p in $pids; do wait $p; done
SUB=povu-b9ac5d6-wave python3 $X/table.py $R/chrIV $SETS > $R/chrIV.povu-b9ac5d6-wave.tsv
cat $R/chrIV.povu-b9ac5d6-wave.tsv
log "end holdout.sh"
