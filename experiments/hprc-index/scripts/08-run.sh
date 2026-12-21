#!/usr/bin/env bash
# Whole E1/E2 run on octopus09, serial so no two measured jobs overlap. Exit code of each step in logs/<step>.exit
set -euxo pipefail
source $(dirname $0)/config.sh
cd $R
step() { local n=$1; shift; [ -f logs/$n.exit ] && [ "$(cat logs/$n.exit)" = 0 ] && { log "step $n done before, skip"; return 0; }; log "step $n start"; set +e; "$@" > logs/$n.log 2>&1; ec=$?; set -e; echo $ec > logs/$n.exit; log "step $n exit $ec"; [ $ec -eq 0 ]; }
step index.tpa48 bash scripts/04-index.sh tpa48
step index.shred bash scripts/04-index.sh shred
for s in shred impg.tpa.approx impg.tpa; do step query.$s bash scripts/05-query.sh $s; done
step index.paf bash scripts/04-index.sh paf
step query.impg.paf bash scripts/05-query.sh impg.paf
step index.tpa1 bash scripts/04-index.sh tpa1
log done
