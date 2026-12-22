#!/usr/bin/env bash
# Second round on the server alone: builds the RULE branch, runs its tests, s6, scores, the timing batch s7 (2 at a time, 8 threads), scores.
# Usage: setsid nohup 17-driver2.sh COMMIT > $W/logs/driver2.log 2>&1 < /dev/null &   (writes $W/logs/{driver2.pid,score6.done,driver2.done})
set -euxo pipefail
source "$(dirname "$0")/config.sh"
cd $W; echo $$ > logs/driver2.pid; rm -f logs/driver2.done logs/score6.done
trap 'echo "failed: exit $? at line $LINENO" > logs/driver2.done' ERR
scripts/00-build.sh $Y/impg-chain-rule $1 feat/syng-min-chain-ratio > logs/build.rule.log 2>&1
scripts/16-test.sh > logs/test.rule.log 2>&1
scripts/03-sweep.sh scripts/settings/s6.txt 4 > logs/s6.log 2>&1
scripts/07-score.sh > logs/07c.log 2>&1; echo 0 > logs/score6.done
scripts/03-sweep.sh scripts/settings/s7.txt 2 > logs/s7.log 2>&1
scripts/07-score.sh > logs/07d.log 2>&1; echo 0 > logs/driver2.done
