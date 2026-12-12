#!/bin/bash
# Rule ladder (README "Rule (c), nearest species, and the rule ladder"): dump one configuration of 17-opt-grid.py on one alignment variant and
# panel at untangle -w 100, then score it: panel ctl on the 173 confirmed and on the 300 D'Angiolo intervals (33-runscore.py), panel ais on
# the AIS truth (58-ais-score.py).
# Usage: 62-ladder.sh VARIANT PANEL(ctl|ais) NAME CONFIG
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
v=$1; panel=$2; name=$3; cfg=$4
O=$W/opt; L=$O/published/ladder; mkdir -p $L
n=${name}_${v}_$panel
log "start: ladder $n ($cfg)"
if [ $panel = ctl ]; then
  P=$O/panels/ctl; U=$O/detect/$v/untangle/ctl/w100/untangle; Q=AHL#0,AIE#0,AVB#0,CPG_1a#0; T=$O/published/intervals_hom.tsv; AIST=$S/ais_expected.tsv
else
  P=$O/panels/ais; U=$O/detect/$v/ais/untangle/w100/untangle; Q=AIS#1,AIS#2; T=""; AIST=$O/published/ais/ais_truth.tsv
  [ "$(cat $O/detect/$v/ais/55.done)" = 0 ]
fi
$PY -I $S/17-opt-grid.py --panel $panel --untangle $U --untangle-name $n --species $P/$panel.species.tsv --fai $P/$panel.fa.fai \
  --clades $S/clades.tsv --projection $W/recall.projection.tsv --ais $AIST --endcalls $S/endcalls.tsv ${T:+--runs $T} --queries $Q \
  --minlens 0,250 --margins 0.0,0.05 --out $L/$n.grid.tsv --dump "$cfg" > $L/$n.kept.tsv 2> $L/$n.dump.log
log "$n: $(wc -l < $L/$n.kept.tsv) kept segments"
if [ $panel = ctl ]; then
  $PY -I $S/33-runscore.py $O/published/confirmed/intervals_hom.tsv $P/ctl.fa.fai $L/$n.confirmed.missed.tsv $L/$n.kept.tsv > $L/$n.confirmed.score.tsv 2> $L/$n.score.log
  $PY -I $S/33-runscore.py $O/published/intervals_hom.tsv $P/ctl.fa.fai $L/$n.d300.missed.tsv $L/$n.kept.tsv > $L/$n.d300.score.tsv 2>> $L/$n.score.log
  log "$n confirmed: $(tail -1 $L/$n.confirmed.score.tsv); 300: $(tail -1 $L/$n.d300.score.tsv)"
else
  $PY -I $S/58-ais-score.py $O/published/ais/ais_truth.tsv $O/published/ais/ais_zones.tsv $P/ais.fa.fai $n $L/$n.kept.tsv > $L/$n.ais.score.tsv 2> $L/$n.score.log
  log "$n AIS: $(tail -1 $L/$n.ais.score.tsv)"
fi
log "end"
