#!/usr/bin/env bash
# Run attempts one after another from a list file (NAME<TAB>SET<TAB>VARS<TAB>OPTIONS per line), skipping finished ones.
# Usage: CORES=a-b 07-lane.sh LIST
set -euxo pipefail
source "$(dirname "$0")/config.sh"
mkdir -p "$R/attempts"
log "start lane $1 on cores $CORES"
while IFS=$'\t' read -r name set envs opts; do
  [ -f "$R/attempts/$set.$name.done" ] && { log "skip $set.$name (done)"; continue; }
  bash "$RS/06-attempt.sh" "$name" "$set" "$envs" $opts > "$R/attempts/$set.$name.log" 2>&1
done < "$1"
log "end lane $1"
