#!/usr/bin/env bash
# Sample the main-thread stack of one of OUR impg runs (never another agent's PID) N times with gdb, D seconds apart,
# and count the frames, to tell an endless loop (same frames, no progress) from a slow serial step.
# Usage: stall-stacks.sh <run dir> <N> <D>   (on lambda01)
set -euxo pipefail
RUN=$1; N=$2; D=$3
P=$(pgrep -u "$USER" -f "$RUN/in.fa.gz" | while read -r p; do [[ "$(readlink /proc/$p/exe)" == */impg ]] && echo "$p"; done)
[ -n "$P" ] || { echo "no impg process for $RUN" >&2; exit 1; }
echo "[$(TZ=MST7 date '+%F %T MST')] sampling PID $P ($(tr '\0' ' ' < /proc/$P/cmdline | cut -c1-200)) $N times every $D s"
for i in $(seq 1 "$N"); do
  echo "== sample $i $(TZ=MST7 date '+%T MST') utime+stime $(cut -d' ' -f14,15 /proc/$P/stat)"
  timeout 120 gdb -p "$P" -batch -ex "thread 1" -ex "bt 30" 2>/dev/null | grep '^#' | sed -E 's/0x[0-9a-f]+ in //; s/ \(.*//' | cut -c1-200
  sleep "$D"
done
