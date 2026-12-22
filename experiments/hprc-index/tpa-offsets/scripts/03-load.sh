#!/usr/bin/env bash
# Log host load every 30 s, plus up to 3 processes of other users above 50% CPU, until $O/load.stop exists
set -euo pipefail
source $(dirname $0)/config.sh
mkdir -p $O/logs; f=$O/logs/load.$(hostname).tsv
[ -f $f ] || echo -e "time\tload1\tload5\tload15\tother_cpu_gt50" > $f
while [ ! -e $O/load.stop ]; do
  o=$(ps -eo uid,pcpu,comm --sort=-pcpu --no-headers | awk -v me=$(id -u) '$2>50 && $1!=me{print "uid"$1":"$3":"$2}' | head -3 | tr '\n' ',')
  echo -e "$(date '+%F %T %Z')\t$(cut -d' ' -f1-3 /proc/loadavg | tr ' ' '\t')\t${o:-none}" >> $f
  sleep 30
done
