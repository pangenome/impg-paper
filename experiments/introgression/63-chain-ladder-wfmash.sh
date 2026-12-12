#!/bin/bash
# Wait for 55-ais-align.sh wfmash70 (done-file), stop on a non-zero status, then run the 8 ladder configurations on the wfmash70 AIS panel.
# Writes logs/opt/ladder/wfmash70_ais.done with the exit status.
# Usage: 63-chain-ladder-wfmash.sh
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
trap 'echo $? > $W/logs/opt/ladder/wfmash70_ais.done' EXIT
F=$W/opt/detect/wfmash70/ais/55.done
while [ ! -s $F ]; do sleep 60; done
log "55-ais-align.sh wfmash70 status $(cat $F)"
[ "$(cat $F)" = 0 ]
while IFS=$'\t' read n c; do
  $S/62-ladder.sh wfmash70 ais $n "$c" > $W/logs/opt/ladder/${n}_wfmash70_ais.log 2>&1
done < $S/ladder_configs.tsv
log "end"
