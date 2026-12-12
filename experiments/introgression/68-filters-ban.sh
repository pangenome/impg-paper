#!/bin/bash
# Two more sweepga 1:1 filters on the unfiltered alignments of 67-filters.sh (request of the sweepga chain-filter agent, 2026-12-12):
# ban (sweepga e8d374c, target-ban: today's 1:1, chained neighbours may overlap by at most 40 bp) and chainban (sweepga 76cf892, target-chainban:
# 1:1 on chains with the same ban). Then impg index and untangle -w 100 -n 0 (impg d98a430) in the layout of 67-filters.sh, and rule (c)
# with 62-ladder.sh.
# Usage: 68-filters-ban.sh PANEL(ctl|ais)
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
panel=$1
H=$ROOT/ci-tmp/hapseeds/chain11
P=$W/opt/panels/$panel; R=$W/opt/detect/raw/$panel; RAW=$R/aln/alignments.paf
if [ $panel = ctl ]; then Q="AHL#0 AIE#0 AVB#0 CPG_1a#0"; else Q="AIS#1 AIS#2"; fi
log "start: panel $panel, raw PAF $(wc -l < $RAW) records"
for v in ban chainban; do
  $H/target-$v/release/sweepga $RAW --num-mappings 1:1 -t 16 > $R/$v.paf 2> $R/$v.log
  log "$v: $(wc -l < $R/$v.paf) records"
  if [ $panel = ctl ]; then D=$W/opt/detect/$v; O=$D/untangle/ctl/w100/untangle; else D=$W/opt/detect/$v/ais; O=$D/untangle/w100/untangle; fi
  mkdir -p $O $D/aln; cp $R/$v.paf $D/aln/alignments.paf
  $IMPG index -a $D/aln/alignments.paf -i $D/$panel.impg -t $T > $D/index.log 2>&1
  cut -f1,6 $D/aln/alignments.paf | tr '\t' '\n' | sort -u > $D/indexed.txt
  for h in $Q; do
    n=${h/\#/-}
    grep "^$h#" $D/indexed.txt > $O/$n.q.txt
    grep -v "^$h#" $D/indexed.txt > $O/$n.r.txt
    $IMPG untangle -a $D/aln/alignments.paf -i $D/$panel.impg --sequence-files $P/$panel.fa -Q $O/$n.q.txt -R $O/$n.r.txt -w 100 -n 0 -t $T > $O/$n.bedpe 2> $O/$n.log
    log "$v $h: $(wc -l < $O/$n.r.txt) targets, $(grep -vc '^#' $O/$n.bedpe) BEDPE rows"
  done
  [ $panel = ais ] && echo 0 > $D/55.done
  $S/62-ladder.sh $v $panel c "clade,jaccard,best,none,0.0,0,0" > $W/logs/opt/ladder/c_${v}_$panel.log 2>&1
  log "$v $panel: rule (c) scored"
done
log "end"
