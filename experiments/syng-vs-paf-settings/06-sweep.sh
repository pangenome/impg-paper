#!/usr/bin/env bash
# The sweep: PAF -d 1k..50k; SYNG --syng-max-chain-gap 5k..50k at the -d values given. Each setting runs 04-run.sh once
# (skipped when its done file holds 0). Usage: 06-sweep.sh paf PARALLEL THREADS | 06-sweep.sh syng PARALLEL THREADS D...
set -euxo pipefail
source "$(dirname "$0")/config.sh"
tool=$1; par=$2; t=$3; shift 3
if [ $tool = paf ]; then
  for d in 1k 2k 5k 10k 15k 20k 25k 30k 40k 50k; do [ "$(cat $W/runs/paf.d$d.done 2>/dev/null)" = 0 ] || echo "paf $d $t"; done
else
  for d in "$@"; do for g in 5000 10000 15000 20000 25000 30000 40000 50000; do
    [ "$(cat $W/runs/syng.g$g.d$d.done 2>/dev/null)" = 0 ] || echo "syng $g $d $t"; done; done
fi > $W/logs/sweep.$tool.todo
log "sweep $tool: $(wc -l < $W/logs/sweep.$tool.todo) settings to run, $par at a time, $t threads each"
xargs -P $par -L 1 bash -c 'n=$(echo "$@" | tr " " .); "$0" "$@" > '$W'/logs/run.$n.log 2>&1; echo "$* exit $?" >> '$W'/logs/sweep.'$tool'.exits' $W/scripts/04-run.sh < $W/logs/sweep.$tool.todo
log "sweep $tool: $(grep -c 'exit 0$' $W/logs/sweep.$tool.exits) settings exit 0, $(grep -vc 'exit 0$' $W/logs/sweep.$tool.exits) failed"
