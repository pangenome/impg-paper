#!/bin/bash
# 17-opt-grid.py for every panel (ctl ais end y12) and every untangle configuration of untangle_configs.tsv, 24 jobs at a time.
# Output: $W/opt/grid/PANEL.UNTANGLE.tsv, logs next to them.
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
G=$W/opt/grid
P=$W/opt/panels
mkdir -p $G
log "start: grid of every caller configuration, panels ctl ais end y12"
tail -n +2 $S/untangle_configs.tsv | cut -f1 | while read -r u; do for p in ctl ais end y12; do echo "$p $u"; done; done > $G/jobs.txt
log "$(wc -l < $G/jobs.txt) jobs"
export W S P G PY
xargs -P 24 -L 1 bash -c 'set -euo pipefail; p=$0; u=$1; $PY -I $S/17-opt-grid.py --panel $p --untangle $W/opt/untangle/$p/$u/untangle --untangle-name $u \
  --species $P/$p/$p.species.tsv --fai $P/$p/$p.fa.fai --clades $S/clades.tsv --projection $W/recall.projection.tsv --ais $S/ais_expected.tsv \
  --endcalls $S/endcalls.tsv --out $G/$p.$u.tsv 2> $G/$p.$u.log || { echo "FAILED $p $u" >&2; tail -5 $G/$p.$u.log >&2; exit 255; }' < $G/jobs.txt
for f in $G/*.tsv; do [ "$(wc -l < $f)" = 11201 ] || { log "$f: $(wc -l < $f) lines, expected 11201"; exit 1; }; done
log "end: $(ls $G/*.tsv | wc -l) grid files of 11,200 configurations"
