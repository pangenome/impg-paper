#!/usr/bin/env bash
# User question 2026-12-22: 4 then 3 then 2. Runs 2 + filter (s12), builds 4 then 3 then 2 with 22-adaptive.py from finished runs, scores all.
# Usage: setsid nohup 28-from4to2.sh > $W/logs/from4to2.log 2>&1 &   (writes $W/logs/from4to2.done and $W/logs/from4to2.counts)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
cd $W; rm -f logs/from4to2.done; trap 'echo "failed: exit $? at line $LINENO" > logs/from4to2.done' ERR
scripts/03-sweep.sh scripts/settings/s12.txt 2 > logs/s12.log 2>&1; [ "$(cat logs/s12.done)" = 0 ]
{ python3 -I scripts/22-adaptive.py yeast/runs syng.adapt.none syng.w2.rule10 none syng.adapt432 $S/regions/regions.bed
  python3 -I scripts/22-adaptive.py human/runs adapt.none w2.rule10 none adapt432 $CH/regions/bed.*.bed; } > logs/from4to2.counts
scripts/07-score.sh > logs/07k.log 2>&1; scripts/18-human-halves.sh; echo 0 > logs/from4to2.done
