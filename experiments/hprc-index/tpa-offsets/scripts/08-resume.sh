#!/usr/bin/env bash
# octopus09, 2026-12-21: the before phase (06-run.sh before) was stopped during the 1 Mb queries, because the before
# 10 Mb queries take hours (earlier run: 33 regions in 8,811 s) and the user stopped long HPRC runs; run the after phase
# first, then finish the before 1 Mb queries (05-query.sh skips done regions). Before 10 Mb: the 33 regions of the earlier
# run (hprc-index/tables/query.impg.tpa.approx.tsv, same host and binary). Usage: 08-resume.sh after|before1m
set -euxo pipefail
source $(dirname $0)/config.sh
[[ $1 == after ]] && bash $O/scripts/06-run.sh after
if [[ $1 == before1m ]]; then
  while pgrep -u $(id -u) -f "06-run[.]sh after" > /dev/null; do sleep 60; done; [ -e $O/after.done ]
  bash $O/scripts/05-query.sh before.approx 1000000
  touch $O/before.done $O/load.stop
fi
log "done $1"
