#!/bin/bash
# One alignment variant end to end for the marker runs: 25-detect-align.sh VARIANT w1k (skipped if its w1k untangle of CPG_1a#0 finished),
# 37-variant-untangle.sh VARIANT for each of w500 w250 w100 without an untangle, then 35-runs-grid.sh on w1k, w500, w250, w100
# into the rescore grids of both truths (42-rescore.sh) and 36-runs-summary.py again.
# Usage: 41-variant-runs.sh VARIANT
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
v=$1
O=$W/opt; D=$O/detect/$v
log "start: variant $v"
if [ -s $D/untangle/ctl/w1k/untangle/CPG_1a-0.time ]; then log "$v: alignment and w1k untangle exist, not rerun"; else $S/25-detect-align.sh $v w1k; fi
for u in w500 w250 w100; do
  if [ -s $D/untangle/ctl/$u/untangle/CPG_1a-0.time ]; then log "$v $u: untangle exists, not rerun"; else $S/37-variant-untangle.sh $v $u; fi
done
args=""; for u in w1k w500 w250 w100; do args="$args ${v}_$u=$D/untangle/ctl/$u/untangle"; done
for t in pertruth pertruth_strict; do
  RUNS=$O/$t/runs.tsv $S/35-runs-grid.sh $O/runs/rgrid_$t $args
  $PY -I $S/36-runs-summary.py $O/runs/rgrid_$t $O/runs/rsummary_$t > $O/runs/rsummary_$t.txt
done
log "end"
