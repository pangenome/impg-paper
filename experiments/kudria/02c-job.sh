#!/usr/bin/env bash
# One job line of jobs.tsv (LABEL<TAB>TOOL<TAB>TARGET<TAB>ARGS) for 02b-parallel.sh: runs 01-align.sh, log in $W/logs/LABEL.TARGET.log.
set -euo pipefail
W=/tmp/impg-paper/kudria
IFS=$'\t' read -r l tl t a <<< "$1"
# shellcheck disable=SC2086
bash $W/scripts/01-align.sh "$l" "$tl" "$t" $a > "$W/logs/$l.$t.log" 2>&1 || { echo "FAILED $l $t" >&2; exit 255; }
echo "[$(TZ=MST7 date '+%F %T MST')] done $l $t"
