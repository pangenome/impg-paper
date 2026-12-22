#!/usr/bin/env bash
# Runs a settings file (lines: human|yeast LABEL BASE|FIX|NEW|RATIO|RULE|TILED|ADAPT|SECOND|DOWN THREADS [impg options]), PAR at a time; skips settings whose done file holds 0.
# Usage: 03-sweep.sh SETTINGS PAR   (writes $W/logs/NAME.exits and NAME.done, the number of failed settings)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
n=$(basename $1 .txt); rm -f $W/logs/$n.done; : > $W/logs/$n.exits
while read -r set lab rest; do
  p=$W/human/runs/$lab; [ $set = yeast ] && p=$W/yeast/runs/syng.$lab
  [ "$(cat $p.done 2>/dev/null)" = 0 ] || echo "$([ $set = human ] && echo 01-human-run.sh || echo 02-yeast-run.sh) $set $lab $rest"
done < $1 > $W/logs/$n.todo
log "sweep $n: $(wc -l < $W/logs/$n.todo) of $(wc -l < $1) settings, $2 at a time"
xargs -r -P $2 -L 1 bash -c 's=$1; t=$2; shift 2; "$0/$s" "$@" > '$W'/logs/run.$t.$1.log 2>&1; echo "$t $1 exit $?" >> '$W'/logs/'$n'.exits' $W/scripts < $W/logs/$n.todo
awk '$NF != 0 {n++} END {print n + 0}' $W/logs/$n.exits > $W/logs/$n.done
log "end sweep $n: $(wc -l < $W/logs/$n.exits) runs, $(cat $W/logs/$n.done) failed"
