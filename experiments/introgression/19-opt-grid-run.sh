#!/bin/bash
# 17-opt-grid.py for every panel (ctl ais end y12) and every untangle configuration of untangle_configs.tsv, 24 jobs at a time.
# Output: $W/opt/grid/PANEL.UNTANGLE.tsv, logs next to them.
# Usage: 19-opt-grid-run.sh [UNTANGLE_ROOT GRID_DIR PANEL...] (default: $W/opt/untangle $W/opt/grid ctl ais end y12)
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
U=${1:-$W/opt/untangle}
G=${2:-$W/opt/grid}
PANELS="${*:3}"; PANELS=${PANELS:-ctl ais end y12}
P=$W/opt/panels
mkdir -p $G
log "start: grid of every caller configuration, untangle root $U, panels $PANELS, out $G"
tail -n +2 $S/untangle_configs.tsv | cut -f1 | while read -r u; do for p in $PANELS; do if [ -d $U/$p/$u ]; then echo "$p $u"; fi; done; done > $G/jobs.txt
log "$(wc -l < $G/jobs.txt) jobs"
export W S P G PY U
xargs -P 24 -L 1 bash -c 'set -euo pipefail; p=$0; u=$1; $PY -I $S/17-opt-grid.py --panel $p --untangle $U/$p/$u/untangle --untangle-name $u \
  --species $P/$p/$p.species.tsv --fai $P/$p/$p.fa.fai --clades $S/clades.tsv --projection $W/recall.projection.tsv --ais $S/ais_expected.tsv \
  --endcalls $S/endcalls.tsv --out $G/$p.$u.tsv 2> $G/$p.$u.log || { echo "FAILED $p $u" >&2; tail -5 $G/$p.$u.log >&2; exit 255; }' < $G/jobs.txt
for f in $G/*.tsv; do [ "$(wc -l < $f)" = 11201 ] || { log "$f: $(wc -l < $f) lines, expected 11201"; exit 1; }; done
log "end: $(ls $G/*.tsv | wc -l) grid files of 11,200 configurations"
