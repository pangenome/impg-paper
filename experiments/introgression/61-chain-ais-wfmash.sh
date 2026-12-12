#!/bin/bash
# Wait for 55-ais-align.sh wfmash70 (done-file), stop on a non-zero status, then score it with 59-ais-score.sh.
# Usage: 61-chain-ais-wfmash.sh
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
F=$W/opt/detect/wfmash70/ais/55.done
while [ ! -s $F ]; do sleep 60; done
log "55-ais-align.sh wfmash70 status $(cat $F)"
[ "$(cat $F)" = 0 ]
$S/59-ais-score.sh wfmash70
log "end"
