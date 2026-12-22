#!/usr/bin/env bash
# octopus09 driver. Usage: 06-run.sh before|after. Steps run one at a time; the load sampler stops when both phases wrote their done file.
set -euxo pipefail
source $(dirname $0)/config.sh
P=$1; mkdir -p $O/logs
pgrep -u $(id -u) -f "03-load[.]sh" > /dev/null || (cd $O/scripts && setsid nohup bash ./03-load.sh >> $O/logs/load.log 2>&1 < /dev/null &)
log "phase $P start on $(hostname)"
bash $O/scripts/04-index.sh $P
if [[ $P == before ]]; then
  log "md5 of the rerun before index and the earlier one"; md5sum $O/idx/before.t48.impg $R/idx/tpa.t48.impg
  for s in 10000 100000 1000000 10000000; do bash $O/scripts/05-query.sh before.approx $s; done
else
  for s in 10000 100000 1000000 10000000; do bash $O/scripts/05-query.sh after.approx $s; done
  for s in 10000 100000 1000000 10000000; do bash $O/scripts/05-query.sh after.exact $s; done
fi
touch $O/$P.done; [ -e $O/before.done ] && [ -e $O/after.done ] && touch $O/load.stop
log "phase $P done"
