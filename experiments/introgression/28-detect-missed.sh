#!/bin/bash
# Missed D'Angiolo segments of one configuration on panel ctl: kept segments (17-opt-grid.py --dump) then 23-opt-missed.py.
# Usage: 28-detect-missed.sh NAME UNTANGLE_DIR MODE METRIC SCREF MIND MARGIN BRIDGE MINLEN
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
name=$1; U=$2; mode=$3; metric=$4; scref=$5; mind=$6; margin=$7; bridge=$8; minlen=$9
P=$W/opt/panels/ctl
O=$W/opt/detect/missed/$name; mkdir -p $O
log "start: $name, untangle $U, $mode $metric $scref $mind margin $margin bridge $bridge minimum $minlen"
$PY -I $S/17-opt-grid.py --panel ctl --untangle $U --untangle-name x --species $P/ctl.species.tsv --fai $P/ctl.fa.fai --clades $S/clades.tsv \
  --projection $W/recall.projection.tsv --ais $S/ais_expected.tsv --endcalls $S/endcalls.tsv --out $O/grid.tsv \
  --dump "$mode,$metric,$scref,$mind,$margin,$bridge,$minlen" 2> $O/dump.log > $O/kept.tsv
$PY -I $S/23-opt-missed.py $U $P/ctl.species.tsv $S/clades.tsv $P/ctl.fa.fai $W/recall.projection.tsv $O/kept.tsv $mode $metric $scref $mind $margin > $O/missed.tsv 2> $O/missed.log
cat $O/missed.log >&2
log "end"
