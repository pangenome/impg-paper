#!/usr/bin/env bash
# Build a syng index of yeast11 with smer length S and syncmer length L, with time and size logged.
# Usage: 03-index.sh WORK S L   -> WORK/idx/s<S>_L<L>/yeast11.syng.*, WORK/logs/index-s<S>_L<L>.{log,time}
set -euxo pipefail
W=$1; S=$2; L=$3
I=$W/impg-2c123bf/target/release/impg
FA=/mnt/nvme3n1/guarracino/impg-paper/yeast235/input/yeast11.fa
D=$W/idx/s${S}_L${L}; mkdir -p "$D"
export TMPDIR=$W/tmp
echo "[$(date -Is)] start index s=$S L=$L"
/usr/bin/time -v -o "$W/logs/index-s${S}_L${L}.time" "$I" syng -f "$FA" -o "$D/yeast11.syng" --smer-length "$S" --syncmer-length "$L" -t 8 -v 1 > "$W/logs/index-s${S}_L${L}.log" 2>&1
grep -E "Elapsed|Maximum resident" "$W/logs/index-s${S}_L${L}.time"
echo "[$(date -Is)] end index s=$S L=$L: $(du -cb "$D"/yeast11.syng.* | tail -1 | cut -f1) bytes"
