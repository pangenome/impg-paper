#!/usr/bin/env bash
# The timing half of 23-driver5.sh, started without waiting for the last region of graph/02-score.py: 4, 3, adaptive and main in one batch (s10, 2 at a time), then the scores.
# Usage: setsid nohup 24-driver6.sh > $W/logs/driver6.log 2>&1 &   (writes $W/logs/driver6.done)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
cd $W; rm -f logs/driver6.done; trap 'echo "failed: exit $? at line $LINENO" > logs/driver6.done' ERR
scripts/03-sweep.sh scripts/settings/s10.txt 2 > logs/s10.log 2>&1
[ "$(cat logs/s10.done)" = 0 ]
scripts/07-score.sh > logs/07h.log 2>&1; scripts/18-human-halves.sh; echo 0 > logs/driver6.done
