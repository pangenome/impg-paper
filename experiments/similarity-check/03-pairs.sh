#!/usr/bin/env bash
# edlib and ksw2 on every pair of sequences of every region (pairs.cpp, built by 03-build.sh). Usage: sbatch -c 24 ... "bash $W/scripts/03-pairs.sh THREADS"
set -euxo pipefail
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
rm -f $W/03.done $W/03.failed; trap 'touch $W/03.failed' ERR; log "start on $(hostname), $1 threads"
cat $W/bed/genes.bed $W/bed/windows.bed | awk -v L=$L '{print $4 "\t" L "/impg/" $4 "/maf"}' > $W/pairs/list.tsv
timed pairs $W/bin/pairs $1 < $W/pairs/list.tsv > $L/pairs.tsv 2> $W/logs/pairs.log
log "$(($(wc -l < $L/pairs.tsv) - 1)) pairs"; touch $W/03.done
