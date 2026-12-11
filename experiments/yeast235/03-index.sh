#!/usr/bin/env bash
# Step 3: impg index of each of the 12 alignment sets of a subset (FastGA none and wfmash none, giant:0.99,
# tree:5:2:0.05, each in PAF, 1ALN and TPA). Usage: 03-index.sh SUB
# Writes $ROOT/analysis/SUB/inputs.tsv (label, alignment file, index) and appends cost to analysis/SUB/steps.tsv.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SUB=$1
A=$ROOT/analysis/$SUB
FA=$ROOT/input/$SUB.fa
mkdir -p "$A/index"
log "start 03-index: subset $SUB, sequences $FA, impg $IMPG ($($IMPG --version)), threads $THREADS"
mapfile -t rows < <(align_inputs "$SUB")
: > "$A/inputs.tsv"
for row in "${rows[@]}"; do
  label=${row%%$'\t'*}; file=${row#*$'\t'}
  [ -s "$file" ] || { log "missing alignment file $file"; exit 1; }
  timed "$A/steps.tsv" "index.$label" "$IMPG" index -a "$file" -i "$A/index/$label.impg" --sequence-files "$FA" -f -t "$THREADS" > "$A/index/$label.log" 2>&1
  printf '%s\t%s\t%s\n' "$label" "$file" "$A/index/$label.impg" >> "$A/inputs.tsv"
  log "index $label: alignments $(stat -c %s "$file") bytes, index $(stat -c %s "$A/index/$label.impg") bytes"
done
log "end 03-index: $(wc -l < "$A/inputs.tsv") indexes"
