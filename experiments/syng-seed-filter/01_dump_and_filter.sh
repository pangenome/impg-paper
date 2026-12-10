#!/usr/bin/env bash
# Part A: dump the yeast11 syng graph (raw GFA), count node occurrences, place S288C#0 syncmers,
# and reproduce the seed-frequency filter for every query window.
set -euxo pipefail
W=/tmp/impg-paper/seedfilter
IMPG=$W/impg-9f45c01/target/release/impg
S=$W/scripts
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
log "syng2gfa start"
$IMPG syng2gfa -a $W/data/yeast11.syng -o $W/a/yeast11.raw.gfa --gfa-mode raw -t 8 -v 1 2> $W/a/syng2gfa.log
cat $W/a/syng2gfa.log
N=$(grep -oP '\] \K[0-9]+(?= syncmer segments)' $W/a/syng2gfa.log)
log "syng2gfa end, syncmer nodes N=$N"
python3 -I $S/02_nodes.py $W/a/yeast11.raw.gfa $N $W/data/yeast11.fa 'S288C#0#' $W/a
python3 -I $S/03_filter.py $W/a $W/data/yeast11.fa.fai 'S288C#0#' 100000 $W/a
wc -l $W/a/*.tsv
log "done"
