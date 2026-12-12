#!/usr/bin/env bash
# Launch the COSIGT shards (04-cosigt-run.sh) of both region sets in the background: genotyping and truth graphs.
# Regions are dealt round robin to the shards. Each shard writes cosigt-runs/<NAME>/done when it ends.
# Usage: [START=k] [SRC=regions.bed] 07-launch-cosigt.sh SET TARGET_KIND CORES_LIST...   (TARGET_KIND geno|truth; one core
# list per shard; shards are numbered from START, default 1; SRC defaults to regions/SET.refined.bed)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SET=$1; KIND=$2; shift 2
NS=$#; TGT=cosigt; [ "$KIND" = truth ] && TGT=graph
START=${START:-1}; SRC=${SRC:-$W/regions/$SET.refined.bed}
i=$((START - 1))
for cpus in "$@"; do
  i=$((i + 1)); b=$W/regions/$SET.shard$i.of$NS.bed
  [ ! -e "$W/cosigt-runs/$SET.$KIND.$i" ] || { log "$W/cosigt-runs/$SET.$KIND.$i exists"; exit 1; }
  awk -v n="$NS" -v i="$((i - START + 1))" '(NR - 1) % n == i - 1' "$SRC" > "$b"
  log "$SET.$KIND.$i: $(wc -l < "$b") regions, cores $cpus"
  nohup bash "$S/04-cosigt-run.sh" "$SET.$KIND.$i" "$b" "$TGT" "$cpus" > "$W/cosigt-$SET.$KIND.$i.log" 2>&1 &
  echo "$!" > "$W/cosigt-$SET.$KIND.$i.pid"
  sleep 20   # make init/check of the shards one after the other
done
