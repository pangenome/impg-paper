#!/bin/bash
# Kept segments of chosen configurations (17-opt-grid.py --dump on the four Alpechin queries), then 33-runscore.py on each alone and on
# their union. Each spec: NAME=UNTANGLE_DIR=MODE,METRIC,SCREF,MIND,MARGIN,BRIDGE,MINLEN[=CLADES_TSV] (default clades: $S/clades.tsv)
# Usage: 38-union.sh OUT_DIR SPEC...
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
O=$1; shift
mkdir -p $O
P=$W/opt/panels/ctl
log "start: union of $# configurations, out $O"
files=()
for spec in "$@"; do
  IFS='=' read -r n d cfg cl <<< "$spec"
  cl=${cl:-$S/clades.tsv}
  if [ ! -s $O/$n.kept.tsv ]; then
    $PY -I $S/17-opt-grid.py --panel ctl --untangle $d --untangle-name $n --species $P/ctl.species.tsv --fai $P/ctl.fa.fai --clades $cl \
      --projection $W/recall.projection.tsv --ais $S/ais_expected.tsv --endcalls $S/endcalls.tsv --runs $W/opt/pertruth/runs.tsv \
      --queries AHL#0,AIE#0,AVB#0,CPG_1a#0 --minlens 0,250,500,1000,2000,3000 --out $O/$n.grid.tsv --dump "$cfg" > $O/$n.kept.tsv 2> $O/$n.dump.log
  fi
  log "$n ($d, $cfg, clades $cl): $(wc -l < $O/$n.kept.tsv) kept segments"
  $PY -I $S/33-runscore.py $W/opt/pertruth/runs.tsv $P/ctl.fa.fai $O/$n.missed.tsv $O/$n.kept.tsv > $O/$n.score.tsv 2>> $O/score.log
  files+=($O/$n.kept.tsv)
done
$PY -I $S/33-runscore.py $W/opt/pertruth/runs.tsv $P/ctl.fa.fai $O/union.missed.tsv "${files[@]}" > $O/union.score.tsv 2>> $O/score.log
cat $O/union.score.tsv >&2
log "end"
