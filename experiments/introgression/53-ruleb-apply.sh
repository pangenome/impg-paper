#!/bin/bash
# Rule (b): select the frozen configuration of each cross-strain split (51-split-select.py on the published-truth grid of the impg align
# default -w 100), dump its kept segments on the impg align default, hs11 and wfmash70 at -w 100 (17-opt-grid.py --dump), and score them
# on the published homozygous intervals (33-runscore.py).
# Usage: 53-ruleb-apply.sh
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
O=$W/opt; P=$O/panels/ctl; D=$O/published
log "start: rule (b)"
$PY -I $S/51-split-select.py $D/grid/def_w100.tsv $D/grid_def_w100.f1.tsv > $D/ruleb_selected.tsv 2> $D/ruleb_select.log
cat $D/ruleb_select.log >&2
for sp in split1 split2; do
  cfg=$(awk -F'\t' -v s=$sp '$1==s && $11=="tune"{print $4","$5","$6","$7","$8","$9","$10}' $D/ruleb_selected.tsv)
  [ -n "$cfg" ]
  for v in def hs11 wfmash70; do
    n=ruleb_${sp}_$v
    $PY -I $S/17-opt-grid.py --panel ctl --untangle $O/detect/$v/untangle/ctl/w100/untangle --untangle-name $n --species $P/ctl.species.tsv \
      --fai $P/ctl.fa.fai --clades $S/clades.tsv --projection $W/recall.projection.tsv --ais $S/ais_expected.tsv --endcalls $S/endcalls.tsv \
      --runs $D/intervals_hom.tsv --queries AHL#0,AIE#0,AVB#0,CPG_1a#0 --minlens 0,250,500,1000,2000,3000 --out $D/$n.grid.tsv --dump "$cfg" \
      > $D/$n.kept.tsv 2> $D/$n.dump.log
    $PY -I $S/33-runscore.py $D/intervals_hom.tsv $P/ctl.fa.fai $D/$n.hom.missed.tsv $D/$n.kept.tsv > $D/$n.hom.score.tsv 2>> $D/score.log
    log "$n ($cfg): $(tail -1 $D/$n.hom.score.tsv)"
  done
done
log "end"
