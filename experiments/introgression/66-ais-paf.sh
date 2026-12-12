#!/bin/bash
# Score one all-pairs PAF of the y12 panel (yeast12, 12 haplotypes with AIS#1 and AIS#2) on the AIS part of truth A with rule (c):
# impg index and impg untangle -w 100 -n 0 of AIS#1 and AIS#2 (impg d98a430, as 55-ais-align.sh), then 17-opt-grid.py --dump of rule (c)
# and 58-ais-score.py. The 173 Alpechin intervals cannot be scored on y12 (no Alpechin haplotype). Mode clade excludes AIC (clade 02, as AIS).
# Usage: 66-ais-paf.sh PAF LABEL
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
PAF=$1; lab=$2
P=$W/opt/panels/y12; A=$W/opt/published/ais; D=$W/opt/y12paf/$lab; O=$D/untangle; mkdir -p $O
log "start: $lab, PAF $PAF, $(wc -l < $PAF) records"
$IMPG index -a $PAF -i $D/y12.impg -t $T > $D/index.log 2>&1
cut -f1,6 $PAF | tr '\t' '\n' | sort -u > $D/indexed.txt
for h in AIS#1 AIS#2; do
  n=${h/\#/-}
  grep "^$h#" $D/indexed.txt > $O/$n.q.txt
  grep -v "^$h#" $D/indexed.txt > $O/$n.r.txt
  $IMPG untangle -a $PAF -i $D/y12.impg --sequence-files $P/y12.fa -Q $O/$n.q.txt -R $O/$n.r.txt -w 100 -n 0 -t $T > $O/$n.bedpe 2> $O/$n.log
  log "$lab $h: $(wc -l < $O/$n.q.txt) query contigs, $(wc -l < $O/$n.r.txt) targets, $(grep -vc '^#' $O/$n.bedpe) BEDPE rows"
done
$PY -I $S/17-opt-grid.py --panel ais --untangle $O --untangle-name $lab --species $P/y12.species.tsv --fai $P/y12.fa.fai --clades $S/clades.tsv \
  --projection $W/recall.projection.tsv --ais $A/ais_truth.tsv --endcalls $S/endcalls.tsv --queries AIS#1,AIS#2 --minlens 0 --margins 0.0 \
  --out $D/grid.tsv --dump "clade,jaccard,best,none,0.0,0,0" > $D/rulec.kept.tsv 2> $D/dump.log
grep "excluded in mode clade" $D/dump.log >&2
$PY -I $S/58-ais-score.py $A/ais_truth.tsv $A/ais_zones.tsv $P/y12.fa.fai $lab $D/rulec.kept.tsv > $D/score.tsv 2> $D/score.log
cat $D/score.log >&2
log "end"
