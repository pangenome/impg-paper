#!/bin/bash
# Part 2 of the confirmed truth (README "Confirmed truth"): score the kept segments of rule (a) and of the frozen rule (b) configurations
# (results of 50-published.sh and 53-ruleb-apply.sh) on the D'Angiolo intervals confirmed by Peter et al. 2018 (54-peter-confirm.py).
# Usage: 57-confirmed.sh
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
O=$W/opt; P=$O/panels/ctl; D=$O/published; C=$D/confirmed
mkdir -p $C
log "start: confirmed set"
awk -F'\t' 'NR==1 || $6=="yes"{print $1"\t"$2"\t"$3}' $D/peter2018/confirmed.tsv > $C/confirmed.keys
awk -F'\t' 'NR==FNR{k[$1"\t"$2"\t"$3]=1; next} FNR==1 || k[$1"\t"$2"\t"$3]' $C/confirmed.keys $D/intervals_hom.tsv > $C/intervals_hom.tsv
log "confirmed intervals: $(($(wc -l < $C/intervals_hom.tsv) - 1))"
cp $D/intervals_het.tsv $D/identity_het_*.tsv $C/
for v in def hs11 wfmash70; do
  awk -F'\t' 'NR==FNR{k[$7"\t"$8"\t"$9]=1; next} FNR==1 || k[$2"\t"$3"\t"$4]' $C/intervals_hom.tsv $D/identity_hom_$v.tsv > $C/identity_hom_$v.tsv
  for n in rulea_$v ruleb_split1_$v ruleb_split2_$v; do
    ln -sf $D/$n.kept.tsv $C/$n.kept.tsv
    $PY -I $S/33-runscore.py $C/intervals_hom.tsv $P/ctl.fa.fai $C/$n.hom.missed.tsv $C/$n.kept.tsv > $C/$n.hom.score.tsv 2>> $C/score.log
    log "$n: $(tail -1 $C/$n.hom.score.tsv)"
  done
done
$PY -I $S/52-published-report.py $C $C/final 2>> $C/report.log
log "end"
