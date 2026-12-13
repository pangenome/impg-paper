#!/usr/bin/env bash
# Run 01-yeast.sh for a list of attempts, one after the other, then print the attempt table.
# Usage: 04-attempts.sh IMPG CORES NAME=SPEC=GUARD ...   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
BIN=$1; CORES=$2; shift 2; names=()
for a in "$@"; do IFS== read -r name spec guard <<< "$a"; "$S/01-yeast.sh" "$name" "$BIN" "$spec" "$guard" "$CORES" > "$W/yeast.$name.log" 2>&1; names+=("$name=$W/yeast/$name"); done
python3 -I "$S/03-summary.py" "${names[@]}"
