#!/usr/bin/env bash
# octopus10, after 10-octopus10.sh (index + Shredtools queries): E1 exact queries in parallel (untimed), then the timed serial exact queries
set -euxo pipefail
source $(dirname $0)/config.sh
cd $R
while [ ! -f logs/query.shred.exit ] || pgrep -u $(id -u) -f "scripts/10-octopus10\.sh" > /dev/null; do sleep 30; done
[ "$(cat logs/query.shred.exit)" = 0 ]
bash scripts/12-e1-exact.sh > logs/e1.exact.log 2>&1
rm -f logs/query.impg.tpa.exit
bash scripts/05-query.sh impg.tpa > logs/query.impg.tpa.log 2>&1; echo $? > logs/query.impg.tpa.exit
log done
