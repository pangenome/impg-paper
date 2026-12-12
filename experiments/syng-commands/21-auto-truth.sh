#!/usr/bin/env bash
# untangle -w auto -m 1k -n 0 of the published-truth queries for two builds, scored as 16-untangle-published.sh and as the introgression
# AIS scoring (59-ais-score.sh): ctl panel (4 Alpechin haplotypes, D'Angiolo intervals, rule (a) and the hs11 rule, 33-runscore.py) and
# AIS panel (AIS#1, AIS#2, rule (a) with donors Sp,Sk, 58-ais-score.py). The AIS SYNG index is built once with impg main, as 01-ctl-syng.sh.
# Usage: 21-auto-truth.sh <build>...   (writes $W/untangle/truth-auto-<build>)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
S=$CTL/scripts; PY=/usr/bin/python3; T=$CTL/opt/published/intervals_hom.tsv; A=$CTL/opt/published/ais
PC=$CTL/opt/panels/ctl; PA=$CTL/opt/panels/ais
HC=$CTL/opt/detect/hs11/untangle/ctl/w100/untangle; HA=$CTL/opt/detect/hs11/ais/untangle/w100/untangle
CFG=clade,identity,k5,identity:0.9,0.2,5000,0; Q="AHL#0 AIE#0 AVB#0 CPG_1a#0"
SA=$W/syng/ais/ais.syng
if [ ! -s $SA.done ]; then
  mkdir -p $W/syng/ais
  log "start: impg syng of $PA/ais.fa ($(wc -l < $PA/ais.fa.fai) contigs)"
  taskset -c $CORES /usr/bin/time -v -o $W/syng/ais/syng.time $MAINB syng -f $PA/ais.fa -o $SA -t $THREADS -v 1 > $W/syng/ais/syng.log 2>&1
  grep -E 'Elapsed|Maximum resident' $W/syng/ais/syng.time >&2; echo 0 > $SA.done
fi
for b in "$@"; do
  U=$W/bin/$b.impg; O=$W/untangle/truth-auto-$b; mkdir -p $O/ctl $O/ais
  log "start $b: $U"
  for x in ctl:AHL-0:$HC ctl:AIE-0:$HC ctl:AVB-0:$HC ctl:CPG_1a-0:$HC ais:AIS-1:$HA ais:AIS-2:$HA; do
    IFS=: read -r p n h <<< "$x"
    idx=$W/syng/ctl/ctl.syng; fa=$PC/ctl.fa; [ $p = ais ] && { idx=$SA; fa=$PA/ais.fa; }
    taskset -c $CORES /usr/bin/time -f "%e %M" -o $O/$p/$n.time $U untangle -a $idx --sequence-files $fa -Q $h/$n.q.txt -R $h/$n.r.txt \
      -w auto -m 1k -n 0 -t $THREADS --syng-max-chain-gap $GAP > $O/$p/$n.bedpe 2> $O/$p/$n.log
    log "$b $p $n: $(grep -vc '^#' $O/$p/$n.bedpe) rows, $(cat $O/$p/$n.time) (s, kB)"
  done
  $PY -I $S/49-rule-a.py $O/ctl $PC/ctl.species.tsv $S/clades.tsv $Q > $O/rulea.kept.tsv 2> $O/rulea.log
  $PY -I $S/17-opt-grid.py --panel ctl --untangle $O/ctl --untangle-name $b --species $PC/ctl.species.tsv --fai $PC/ctl.fa.fai --clades $S/clades.tsv \
    --projection $CTL/recall.projection.tsv --ais $S/ais_expected.tsv --endcalls $S/endcalls.tsv --runs $CTL/opt/pertruth/runs.tsv \
    --queries ${Q// /,} --minlens 0,250,500,1000,2000,3000 --out $O/grid.tsv --dump "$CFG" > $O/hs11rule.kept.tsv 2> $O/dump.log
  for r in rulea hs11rule; do
    $PY -I $S/33-runscore.py $T $PC/ctl.fa.fai $O/$r.missed.tsv $O/$r.kept.tsv > $O/$r.score.tsv 2>> $O/score.log
    log "$b published $r: $(tail -1 $O/$r.score.tsv)"
  done
  DONORS=Sp,Sk $PY -I $S/49-rule-a.py $O/ais $PA/ais.species.tsv $S/clades.tsv AIS#1 AIS#2 > $O/ais.rulea.kept.tsv 2> $O/ais.rulea.log
  $PY -I $S/58-ais-score.py $A/ais_truth.tsv $A/ais_zones.tsv $PA/ais.fa.fai rulea_$b $O/ais.rulea.kept.tsv > $O/ais.rulea.score.tsv 2>> $O/score.log
  log "$b AIS rulea: $(tail -1 $O/ais.rulea.score.tsv)"
done
log end
