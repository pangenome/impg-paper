#!/usr/bin/env bash
# Every impg command of the check on the 5 gene regions and the 1,225 windows (02-impg.py).
# Usage: sbatch -p highmem -w octopus02 -c 24 --mem 200G --wrap "bash $W/scripts/02-impg.sh CPUS GB"
set -euxo pipefail
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
rm -f $W/02.done $W/02.failed; trap 'touch $W/02.failed' ERR
mkdir -p $L/tmp $L/impg; log "start on $(hostname)"
$PY $W/scripts/02-impg.py $W $L $1 $2
du -sh $L/impg >&2; touch $W/02.done; log done
