#!/usr/bin/env bash
# Effect of the longest homolog of a region on the common alignment (15-longest.py). Usage: 15-longest.sh CPUS GB
set -euxo pipefail
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
rm -rf $L/longest; mkdir -p $L/longest; log "start on $(hostname)"
timed longest $PY $W/scripts/15-longest.py run $W $L $1 $2
timed longest_join $PY $W/scripts/15-longest.py join $W $L
