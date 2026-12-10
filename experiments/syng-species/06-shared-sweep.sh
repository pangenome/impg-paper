#!/usr/bin/env bash
# Shared-syncmer analysis (02-shared.py) for several smer lengths S, syncmer lengths L and walk anchor counts W. Each item is S:L:W.
# Usage: 06-shared-sweep.sh WORK S:L:W...
set -euxo pipefail
W=$1; shift
B=/mnt/nvme3n1/guarracino/impg-paper/yeast235
FA=$B/input/yeast11.fa
cd "$W"
for x in "$@"; do
  IFS=: read -r s l w <<< "$x"
  [ -s syn/s${s}_L${l}.tsv ] || ./syncmers "$s" "$l" 7 < "$FA" > syn/s${s}_L${l}.tsv
  echo "[$(date -Is)] start shared s=$s L=$l W=$w"
  python3 scripts/02-shared.py syn/s${s}_L${l}.tsv "$l" $B/ci-tmp/window-offtarget/windows.tsv $B/ci-tmp/window-offtarget/out/fastga res/01-divergence.haps.tsv res/02-shared.s${s}_L${l}_W${w} "$w" > logs/02-shared.s${s}_L${l}_W${w}.log 2>&1
  echo "[$(date -Is)] end shared s=$s L=$l W=$w"
done
