#!/usr/bin/env bash
# Everything that is left, on the server alone: waits for the detached sweeps s1-s4 and yeast12 (done files), scores (07-score.sh), runs the
# timing batch s5 (2 settings at a time, 8 threads each, nothing else of this experiment running), scores again with the times.
# Usage: setsid nohup 12-driver.sh > $W/logs/driver.log 2>&1 < /dev/null &   (writes $W/logs/{driver.pid,score1.done,s5.done,driver.done})
set -euxo pipefail
source "$(dirname "$0")/config.sh"
cd $W; echo $$ > logs/driver.pid; rm -f logs/score1.done logs/driver.done
trap 'echo "failed: exit $? at line $LINENO" > logs/driver.done' ERR
until [ -s logs/s1.done ] && [ -s logs/s2.done ] && [ -s logs/s3.done ] && [ -s logs/s4.done ] && [ -s yeast12/done ]; do sleep 10; done
log "sweeps done, failed settings: $(cat logs/s[1-4].done | paste -sd' ')"
scripts/07-score.sh > logs/07.log 2>&1; echo 0 > logs/score1.done
scripts/03-sweep.sh scripts/settings/s5.txt 2 > logs/s5.log 2>&1
scripts/07-score.sh > logs/07b.log 2>&1; echo 0 > logs/driver.done
log "end driver"
