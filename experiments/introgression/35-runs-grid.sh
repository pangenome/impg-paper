#!/bin/bash
# 17-opt-grid.py with --runs (marker runs of 31-pertruth.py) on the four Alpechin queries of panel ctl, minimum segment 0 to 3 kb,
# for each LABEL=UNTANGLE_DIR (a directory of QUERY.bedpe), 24 jobs at a time.
# Usage: 35-runs-grid.sh GRID_DIR LABEL=UNTANGLE_DIR...
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
G=$1; shift
CL=${CLADES:-$S/clades.tsv}   # CLADES=FILE overrides the clade table (for example every S. cerevisiae target in the query clade)
RT=${RUNS:-$W/opt/pertruth/runs.tsv}   # RUNS=FILE overrides the marker runs (for example the strict runs)
mkdir -p $G
P=$W/opt/panels/ctl
log "start: run-scored grid, out $G, clades $CL, runs $RT, $# untangle sets"
printf '%s\n' "$@" | tr '=' ' ' > $G/jobs.txt
export W S P G PY CL RT
xargs -P 24 -L 1 bash -c 'set -euo pipefail; u=$0; d=$1; $PY -I $S/17-opt-grid.py --panel ctl --untangle $d --untangle-name $u \
  --species $P/ctl.species.tsv --fai $P/ctl.fa.fai --clades $CL --projection $W/recall.projection.tsv --ais $S/ais_expected.tsv \
  --endcalls $S/endcalls.tsv --runs $RT --queries AHL#0,AIE#0,AVB#0,CPG_1a#0 --minlens 0,250,500,1000,2000,3000 \
  --out $G/$u.tsv 2> $G/$u.log || { echo "FAILED $u" >&2; tail -5 $G/$u.log >&2; exit 255; }' < $G/jobs.txt
for f in $G/*.tsv; do [ "$(wc -l < $f)" = 13441 ] || { log "$f: $(wc -l < $f) lines, expected 13441"; exit 1; }; done
log "end: $(ls $G/*.tsv | wc -l) grid files"
