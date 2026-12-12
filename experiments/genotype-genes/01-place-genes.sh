#!/usr/bin/env bash
# Task 1: place every nuclear SGD R64 gene on S288C#0 (Yue 2017 assembly) by exact match, else minimap2 (place_all_genes.py).
# Usage: 01-place-genes.sh   (lambda01; CORES = taskset core list)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
mkdir -p "$W/genes"
log "start gene placement: $SGD_GFF ($(md5sum "$SGD_GFF" | cut -d' ' -f1), $(zcat "$SGD_GFF" | grep -E '^#!(assembly|date-produced)' | paste -sd' ')), assembly $PFA"
timed "$W/genes/steps.tsv" place taskset -c "$CORES" python3 -I "$S/place_all_genes.py" "$SGD_GFF" "$PFA" 'S288C#0#' "$TOOLS/minimap2" 16 "$W/genes/genes.S288C" 2> "$W/genes/place.log"
tail -3 "$W/genes/place.log" >&2
log "methods: $(tail -n +2 "$W/genes/genes.S288C.tsv" | cut -f6 | sort | uniq -c | paste -sd' ')"
log "end gene placement"
