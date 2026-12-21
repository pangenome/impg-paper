#!/usr/bin/env bash
# E1 on octopus08 (no timing claims; octopus09 keeps the timed runs): impg index over the 466 merged PAF, then the same 400 queries.
# Needs $R/lists/{paf.txt,regions.tsv} copied from octopus09.
set -euxo pipefail
source $(dirname $0)/config.sh
cd $R; mkdir -p logs
log "host $(hostname), load $(cut -d' ' -f1-3 /proc/loadavg)"
bash scripts/04-index.sh paf > logs/index.paf.log 2>&1
bash scripts/05-query.sh impg.paf > logs/query.impg.paf.log 2>&1
log done
