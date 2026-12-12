#!/usr/bin/env bash
# untangle -w 100 -n 0 of the four Alpechin haplotypes on the SYNG index of the ctl panel, with the query and target lists of the
# hs11 -w 100 run (experiments/introgression 37-variant-untangle.sh), then the paper call rule (clade identity k5 identity:0.9 0.2 5 kb 0)
# and the run scores against the strict and the D'Angiolo-marker truth (17-opt-grid.py --dump, 33-runscore.py, as 38-union.sh).
# Usage: 03-untangle.sh <build name> (binary copied to $W/bin/<name>.impg)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
U=$W/bin/$1.impg                                      # copy of the build, so a later cargo run cannot relink it mid-run
S=$CTL/scripts; P=$CTL/opt/panels/ctl; PY=/usr/bin/python3
H=$CTL/opt/detect/hs11/untangle/ctl/w100/untangle     # hs11 -w 100: lists, BEDPE, time
O=$W/untangle/ctl-w100; mkdir -p $O
CFG=clade,identity,k5,identity:0.9,0.2,5000,0
log "start: $U on $W/syng/ctl/ctl.syng, $THREADS threads on cores $CORES"
for n in AHL-0 AIE-0 AVB-0 CPG_1a-0; do
  taskset -c $CORES /usr/bin/time -v -o $O/$n.time $U untangle -a $W/syng/ctl/ctl.syng --sequence-files $P/ctl.fa \
    -Q $H/$n.q.txt -R $H/$n.r.txt -w 100 -n 0 -t $THREADS --syng-max-chain-gap $GAP > $O/$n.bedpe 2> $O/$n.log
  log "$n: $(grep -vc '^#' $O/$n.bedpe) BEDPE rows (hs11: $(grep -vc '^#' $H/$n.bedpe)), $(grep -E 'Elapsed|Maximum res' $O/$n.time | awk '{print $NF}' | tr '\n' ' ')"
done
for d in syng=$O hs11=$H; do
  n=${d%%=*}; u=${d#*=}
  $PY -I $S/17-opt-grid.py --panel ctl --untangle $u --untangle-name $n --species $P/ctl.species.tsv --fai $P/ctl.fa.fai --clades $S/clades.tsv \
    --projection $CTL/recall.projection.tsv --ais $S/ais_expected.tsv --endcalls $S/endcalls.tsv --runs $CTL/opt/pertruth/runs.tsv \
    --queries AHL#0,AIE#0,AVB#0,CPG_1a#0 --minlens 0,250,500,1000,2000,3000 --out $O/$n.grid.tsv --dump "$CFG" > $O/$n.kept.tsv 2> $O/$n.dump.log
  for t in pertruth_strict pertruth; do
    $PY -I $S/33-runscore.py $CTL/opt/$t/runs.tsv $P/ctl.fa.fai $O/$n.$t.missed.tsv $O/$n.kept.tsv > $O/$n.$t.score.tsv 2>> $O/score.log
  done
  log "$n: $(wc -l < $O/$n.kept.tsv) kept segments"
done
# the recomputed hs11 scores must equal the committed ones
cmp $O/hs11.pertruth_strict.score.tsv $CTL/opt/runs/final/hs11_w100.pertruth_strict.score.tsv
for t in pertruth_strict pertruth; do paste $O/syng.$t.score.tsv $O/hs11.$t.score.tsv >&2; done
log "end"
