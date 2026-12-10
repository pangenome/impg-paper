#!/usr/bin/env bash
# Run 04-query.sh for a list of settings. Each line of SETTINGS_TSV: name <TAB> index dir under WORK/idx <TAB> impg query options.
# Usage: 07-query-sweep.sh WORK SETTINGS_TSV
set -euxo pipefail
W=$1; T=$2
while IFS=$'\t' read -r name idx opts; do
  [ -e "$W/out/$name.done" ] && { echo "[$(date -Is)] skip $name: done"; continue; }
  bash "$W/scripts/04-query.sh" "$W" "$name" "$W/idx/$idx/yeast11.syng" $opts
done < "$T"
echo "[$(date -Is)] all settings of $T done"
