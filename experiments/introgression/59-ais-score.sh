#!/bin/bash
# AIS part of the confirmed truth: rule (a) (49-rule-a.py, donors S. paradoxus and S. kudriavzevii) and the two frozen rule (b) configurations
# of the Alpechin split (opt/published/ruleb_selected.tsv, dumped with 17-opt-grid.py --panel ais) on the untangle -w 100 output of
# 55-ais-align.sh, scored by 58-ais-score.py on the AIS truth of 56-ais-truth.py.
# Usage: 59-ais-score.sh VARIANT
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
v=$1
O=$W/opt; P=$O/panels/ais; A=$O/published/ais; U=$O/detect/$v/ais/untangle/w100/untangle
[ "$(cat $O/detect/$v/ais/55.done)" = 0 ]
mkdir -p $A/scores
log "start: AIS scoring, variant $v"
DONORS=Sp,Sk $PY -I $S/49-rule-a.py $U $P/ais.species.tsv $S/clades.tsv AIS#1 AIS#2 > $A/rulea_$v.kept.tsv 2> $A/rulea_$v.log
cat $A/rulea_$v.log >&2
$PY -I $S/58-ais-score.py $A/ais_truth.tsv $A/ais_zones.tsv $P/ais.fa.fai rulea_$v $A/rulea_$v.kept.tsv > $A/scores/rulea_$v.tsv 2>> $A/score.log
for sp in split1 split2; do
  cfg=$(awk -F'\t' -v s=$sp '$1==s && $11=="tune"{print $4","$5","$6","$7","$8","$9","$10}' $O/published/ruleb_selected.tsv)
  [ -n "$cfg" ]
  n=ruleb_${sp}_$v
  $PY -I $S/17-opt-grid.py --panel ais --untangle $U --untangle-name $n --species $P/ais.species.tsv --fai $P/ais.fa.fai --clades $S/clades.tsv \
    --projection $W/recall.projection.tsv --ais $A/ais_truth.tsv --endcalls $S/endcalls.tsv --queries AIS#1,AIS#2 \
    --minlens 0,250,500,1000,2000,3000 --out $A/$n.grid.tsv --dump "$cfg" > $A/$n.kept.tsv 2> $A/$n.dump.log
  $PY -I $S/58-ais-score.py $A/ais_truth.tsv $A/ais_zones.tsv $P/ais.fa.fai $n $A/$n.kept.tsv > $A/scores/$n.tsv 2>> $A/score.log
  log "$n ($cfg): $(tail -1 $A/scores/$n.tsv)"
done
log "rulea_$v: $(tail -1 $A/scores/rulea_$v.tsv)"
log "end"
