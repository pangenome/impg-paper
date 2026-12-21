#!/usr/bin/env bash
# Subset, then old and new default one after the other (same CPUs, so neither slows the other). Usage: run-all.sh  (on lambda01, detached)
source "$(dirname "$0")/config.sh"
rm -f "$W/run-all.done" "$W/run-all.exit"; trap 'echo $? > "$W/run-all.exit"; touch "$W/run-all.done"' EXIT
"$W/scripts/00-subset.sh"
"$W/scripts/01-run.sh" old --fastga-global-seeds --num-mappings many:many || log "old exited $?"
"$W/scripts/01-run.sh" new || log "new exited $?"
column -t -s$'\t' "$W/runs.tsv" >&2
