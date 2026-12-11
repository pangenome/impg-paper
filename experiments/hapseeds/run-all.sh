#!/usr/bin/env bash
# The 4 configurations one after the other (so they never share the pinned CPUs). Usage: run-all.sh   (on lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
mkdir -p "$W/logs"
for cfg in $(cut -d'|' -f1 <<< "$CONFIGS"); do
  "$W/scripts/01-run.sh" "$cfg" > "$W/logs/01-run.$cfg.log" 2>&1
done
log "all configurations done"
