#!/usr/bin/env bash
# Inputs, then the three methods one after the other on every region of config.sh, then the tables. Done-file $GC/all.done.
set -euxo pipefail
S=$(cd "$(dirname "$0")" && pwd); source "$S/config.sh"
for r in $REGIONS; do "$S/01-input.sh" "$r"; done
for r in $REGIONS; do for m in pggb impg-wfmash impg-fastga; do "$S/02-run.sh" "$r" "$m"; done; done
python3 "$S/04-tables.py" > "$GC/tables.txt"
echo 0 > "$GC/all.done"
