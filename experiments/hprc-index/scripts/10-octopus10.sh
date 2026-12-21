#!/usr/bin/env bash
# octopus10 (same CPU as octopus09, AMD EPYC 7402P; octopus08 got loaded by other jobs): exact TPA queries (sequences from FASTA) and Shredtools queries on one host,
# while octopus09 runs the approximate TPA queries. TPA, the 466 .tpa.idx (built on octopus09), bumbl and lists are rsynced from octopus08.
set -euxo pipefail
source $(dirname $0)/config.sh
cd $R
step() { local n=$1; shift; [ -f logs/$n.exit ] && [ "$(cat logs/$n.exit)" = 0 ] && { log "step $n done before, skip"; return 0; }; log "step $n start"; set +e; "$@" > logs/$n.log 2>&1; ec=$?; set -e; echo $ec > logs/$n.exit; log "step $n exit $ec"; [ $ec -eq 0 ]; }
step stage rsync -a octopus08:$R/tpa octopus08:$R/shred octopus08:$R/lists $R/
step index.tpa48 bash scripts/04-index.sh tpa48
for s in shred impg.tpa; do step query.$s bash scripts/05-query.sh $s; done
log done
