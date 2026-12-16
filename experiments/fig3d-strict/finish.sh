#!/usr/bin/env bash
# After run.sh on octopus02 wrote run.done: copy its tables to results/ and draw Fig. 3 (plot.sh). Usage: finish.sh   (on the laptop)
set -euxo pipefail
H=$(cd "$(dirname "$0")" && pwd); W=octopus02:/scratch/guarracino/tmp/impg-paper/fig3d-4c9ab4f
rc=$(ssh octopus02 cat /scratch/guarracino/tmp/impg-paper/fig3d-4c9ab4f/run.done)
[ "$rc" = 0 ] || { echo "run.sh exit $rc, see $W/run.log and $W/strict/logs" >&2; exit 1; }
rsync -a "$W/strict/strict.tsv" "$W/summary.tsv" "$W/gfa.check.tsv" "$H/results/"
rsync -a "$W/run.log" "$H/results/run.log"
cat "$H/results/summary.tsv" "$H/results/strict.tsv"
bash "$H/plot.sh"
echo "[$(date '+%F %T %Z')] end finish.sh"
