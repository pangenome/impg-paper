#!/bin/bash
# Published truth (README "Published truth"): lift the D'Angiolo per-strain intervals (48), identity per interval for each alignment (40),
# rule (a) on each alignment (49) scored on the homozygous intervals (33; the 3 heterozygous intervals are scored in 52-published-report.py), and the 13,440-configuration grid on the
# impg align default -w 100 with per-haplotype run columns (35 with RUNS) for the cross-strain split (rule b, 51-split-select.py).
# Usage: 50-published.sh
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
O=$W/opt; P=$O/panels/ctl; D=$O/published
mkdir -p $D
log "start: published truth"
for s in hom het; do $PY -I $S/48-lift-published.py $S/dangiolo2020_figS1a_perstrain.tsv $O/pertruth $P/ctl.fa.fai $s $D/intervals_$s.tsv 2>> $D/lift.log; done
Q="AHL#0 AIE#0 AVB#0 CPG_1a#0"
for v in def hs11 wfmash70; do
  U=$O/detect/$v/untangle/ctl/w100/untangle
  for q in $Q; do [ -s $U/${q/\#/-}.bedpe ]; done
  for s in hom het; do $PY -I $S/40-run-identity.py $D/intervals_$s.tsv $U $P/ctl.species.tsv $S/clades.tsv $D/identity_${s}_$v.tsv 2>> $D/identity.log; done
  $PY -I $S/49-rule-a.py $U $P/ctl.species.tsv $S/clades.tsv $Q > $D/rulea_$v.kept.tsv 2>> $D/rulea.log
  $PY -I $S/33-runscore.py $D/intervals_hom.tsv $P/ctl.fa.fai $D/rulea_$v.hom.missed.tsv $D/rulea_$v.kept.tsv > $D/rulea_$v.hom.score.tsv 2>> $D/score.log
  log "$v rule (a): $(tail -1 $D/rulea_$v.hom.score.tsv)"
done
RUNS=$D/intervals_hom.tsv $S/35-runs-grid.sh $D/grid def_w100=$O/detect/def/untangle/ctl/w100/untangle
log "end"
