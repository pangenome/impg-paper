#!/usr/bin/env bash
# Log host load every 30 s (UTC), plus up to 3 other processes above 50% CPU, so timed runs can be checked for contention
set -euo pipefail
source $(dirname $0)/config.sh
mkdir -p $R/logs; f=$R/logs/load.$(hostname).tsv
[ -f $f ] || echo -e "utc\tload1\tload5\tload15\ttop_other_cmd" > $f
# stops when the driver (08-run.sh on octopus09, 10-octopus10.sh or 13-octopus10-b.sh on octopus10) has ended
while pgrep -u $(id -u) -f "scripts/(08-run|10-octopus10|13-octopus10-b)\.sh" > /dev/null; do
  o=$(ps -eo user,pcpu,comm --sort=-pcpu --no-headers | awk '$2>50 && $3!="impg" && $3!="python3.11" && $3!="shredtools"{print $1":"$3":"$2}' | head -3 | tr '\n' ',')
  echo -e "$(date -u '+%F %T')\t$(cut -d' ' -f1-3 /proc/loadavg | tr ' ' '\t')\t${o:-none}" >> $f
  sleep 30
done
