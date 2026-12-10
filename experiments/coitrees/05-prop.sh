#!/usr/bin/env bash
# Property check base vs candidate in release (sizes up to 1e6, 5 seeds) and debug (sizes up to 1e4, 3 seeds,
# debug_assert active). Usage: 05-prop.sh HARNESS_DIR LABEL  -> logs/prop.LABEL.{release,debug}.log, logs/prop.LABEL.done
set -euxo pipefail
W=${W:-/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees}
d=$1; label=$2
rm -f "$W/logs/prop.$label.done"
echo "[$(date -Is)] start prop $label release"
"$d/target/release/coitrees-harness" prop 1000000 5 > "$W/logs/prop.$label.release.log" 2>&1
echo "[$(date -Is)] start prop $label debug"
"$d/target/debug/coitrees-harness" prop 10000 3 > "$W/logs/prop.$label.debug.log" 2>&1
tail -n 1 "$W/logs/prop.$label.release.log" "$W/logs/prop.$label.debug.log"
echo "[$(date -Is)] end prop $label"
touch "$W/logs/prop.$label.done"
