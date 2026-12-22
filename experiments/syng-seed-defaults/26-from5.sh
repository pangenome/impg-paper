#!/usr/bin/env bash
# Should the adaptive search start from 5 syncmers? Runs 5 + filter (s11), builds 5 then 4 and 5 then 3 with 22-adaptive.py from finished runs (equal to the prototype for 4 then 3), scores all.
# Usage: setsid nohup 26-from5.sh > $W/logs/from5.log 2>&1 &   (writes $W/logs/from5.done and $W/logs/from5.counts)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
cd $W; rm -f logs/from5.done; trap 'echo "failed: exit $? at line $LINENO" > logs/from5.done' ERR
scripts/03-sweep.sh scripts/settings/s11.txt 2 > logs/s11.log 2>&1; [ "$(cat logs/s11.done)" = 0 ]
for x in 54:w4.rule10 53:b.rule10; do
  python3 -I scripts/22-adaptive.py yeast/runs syng.w5.rule10 syng.${x#*:} none syng.adapt${x%:*} $S/regions/regions.bed
  python3 -I scripts/22-adaptive.py human/runs w5.rule10 ${x#*:} none adapt${x%:*} $CH/regions/bed.*.bed
done > logs/from5.counts
scripts/07-score.sh > logs/07i.log 2>&1; scripts/18-human-halves.sh; echo 0 > logs/from5.done
