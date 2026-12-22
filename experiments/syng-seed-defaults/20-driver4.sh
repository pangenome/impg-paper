#!/usr/bin/env bash
# Fourth round: 4 syncmers per walk seed, with and without the filter, main and (b) with the filter timed in the same batch (s9, 2 at a time), scores.
# Usage: setsid nohup 20-driver4.sh > $W/logs/driver4.log 2>&1 < /dev/null &   (writes $W/logs/driver4.done)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
cd $W; rm -f logs/driver4.done; trap 'echo "failed: exit $? at line $LINENO" > logs/driver4.done' ERR
scripts/03-sweep.sh scripts/settings/s9.txt 2 > logs/s9.log 2>&1
[ "$(cat logs/s9.done)" = 0 ]
scripts/07-score.sh > logs/07f.log 2>&1; scripts/18-human-halves.sh; echo 0 > logs/driver4.done
