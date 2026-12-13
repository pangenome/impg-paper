#!/usr/bin/env bash
# All 326 CMRG regions of the human pilot through 08-human.sh (one thread per region, lanes on CORES), then
# 09-score-human.py. Writes $W/human.done.
# Usage: 10-human-all.sh IMPG CORES   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
BIN=$1; CORES=$2; N=$(taskset -c "$CORES" nproc); export BIN S W
log "start human holdout: $BIN, $N lanes on $CORES"
cut -f1-3 "$GH/scripts/resources/cmrgs_refined.hprcy1.bed" | taskset -c "$CORES" xargs -P "$N" -L 1 bash -c '
  mkdir -p "$W/human/logs"; "$S/08-human.sh" "$BIN" "$0" "$1" "$2" > "$W/human/logs/$0_$1_$2.log" 2>&1 || { echo "$0_$1_$2 failed, see $W/human/logs/$0_$1_$2.log" >&2; exit 255; }'
log "regions done: $(ls "$W"/human/*/done | wc -l)"
cat "$W"/human/*/steps.tsv > "$W/human/steps.tsv"
taskset -c "$CORES" python3 -I "$S/09-score-human.py" "$W/human/score.tsv" "$N" > "$W/human/score.log" 2>&1
echo 0 > "$W/human.done"
log "end human holdout"
