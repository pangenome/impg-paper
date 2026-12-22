#!/usr/bin/env bash
# Third round on the server alone: (b) with the filter (TILED build) and main, b, a+b with the filter timed in the same batch (s8, 2 at a time), scores.
# Usage: setsid nohup 19-driver3.sh COMMIT > $W/logs/driver3.log 2>&1 < /dev/null &   (writes $W/logs/driver3.done)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
cd $W; rm -f logs/driver3.done; trap 'echo "failed: exit $? at line $LINENO" > logs/driver3.done' ERR
scripts/00-build.sh $Y/impg-chain-rule-tiled $1 exp/syng-chain-rule-tiled > logs/build.tiled.log 2>&1
scripts/03-sweep.sh scripts/settings/s8.txt 2 > logs/s8.log 2>&1
scripts/07-score.sh > logs/07e.log 2>&1; scripts/18-human-halves.sh; echo 0 > logs/driver3.done
