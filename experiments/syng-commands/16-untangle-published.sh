#!/usr/bin/env bash
# untangle -w 100 -n 0 of the four Alpechin haplotypes on the ctl SYNG index (as 03-untangle.sh), then two call rules scored with
# 33-runscore.py against the published D'Angiolo homozygous intervals lifted to the haplotypes (introgression-ctl/opt/published):
# rule (a) of 49-rule-a.py, fixed a priori, and the hs11 rule (clade identity k5 identity:0.9 0.2 5 kb 0). The hs11 untangle is
# scored the same way as the reference; its hs11-rule score must equal the introgression agent's file.
# Usage: 16-untangle-published.sh <build name>   (writes $W/untangle/pub-<build>)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
U=$W/bin/$1.impg; S=$CTL/scripts; P=$CTL/opt/panels/ctl; PY=/usr/bin/python3; T=$CTL/opt/published/intervals_hom.tsv
H=$CTL/opt/detect/hs11/untangle/ctl/w100/untangle
O=$W/untangle/pub-$1; mkdir -p $O
CFG=clade,identity,k5,identity:0.9,0.2,5000,0; Q="AHL#0 AIE#0 AVB#0 CPG_1a#0"
log "start: $U ($($U --version)), $THREADS threads on cores $CORES, truth $T ($(grep -vc '^haplotype' $T) intervals)"
for n in AHL-0 AIE-0 AVB-0 CPG_1a-0; do
  taskset -c $CORES /usr/bin/time -f "%e %M" -o $O/$n.time $U untangle -a $W/syng/ctl/ctl.syng --sequence-files $P/ctl.fa \
    -Q $H/$n.q.txt -R $H/$n.r.txt -w 100 -n 0 -t $THREADS --syng-max-chain-gap $GAP > $O/$n.bedpe 2> $O/$n.log
  log "$n: $(grep -vc '^#' $O/$n.bedpe) rows, $(cat $O/$n.time) (s, kB)"
done
for d in syng=$O hs11=$H; do
  n=${d%%=*}; u=${d#*=}
  $PY -I $S/49-rule-a.py $u $P/ctl.species.tsv $S/clades.tsv $Q > $O/$n.rulea.kept.tsv 2> $O/$n.rulea.log
  $PY -I $S/17-opt-grid.py --panel ctl --untangle $u --untangle-name $n --species $P/ctl.species.tsv --fai $P/ctl.fa.fai --clades $S/clades.tsv \
    --projection $CTL/recall.projection.tsv --ais $S/ais_expected.tsv --endcalls $S/endcalls.tsv --runs $CTL/opt/pertruth/runs.tsv \
    --queries ${Q// /,} --minlens 0,250,500,1000,2000,3000 --out $O/$n.grid.tsv --dump "$CFG" > $O/$n.hs11rule.kept.tsv 2> $O/$n.dump.log
  for r in rulea hs11rule; do
    $PY -I $S/33-runscore.py $T $P/ctl.fa.fai $O/$n.$r.missed.tsv $O/$n.$r.kept.tsv > $O/$n.$r.score.tsv 2>> $O/score.log
    log "$n $r: $(tail -1 $O/$n.$r.score.tsv)"
  done
done
cmp <(cut -f1- $O/hs11.hs11rule.score.tsv) $CTL/opt/published/hs11rule_hs11.hom.score.tsv && log "hs11 hs11rule score equals the introgression file"
log end
