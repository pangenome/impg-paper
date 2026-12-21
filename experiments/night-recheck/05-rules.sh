#!/usr/bin/env bash
# lambda01: both introgression rules on one truth, the 173 D'Angiolo 2020 intervals confirmed by Peter 2018 (panel ctl, default alignment).
# rulec: untangle -w 100, nearest species. step07: untangle -w 1k, margin 0.1, bridge 5 kb, at least 10 kb, queries seeing (all) or not seeing (clade) their own clade.
# Usage: 05-rules.sh   (writes $N/rules/*.score.tsv)
set -euxo pipefail
source $(dirname $0)/config.sh
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235; C=$Y/ci-tmp/introgression-ctl; S=$C/scripts; O=$C/opt; P=$O/panels/ctl; D=$O/detect/def; L=$N/rules; CPU=64-127
U=$L/w1k/untangle; mkdir -p $U
for h in AHL#0 AIE#0 AVB#0 CPG_1a#0; do n=${h/\#/-}
  grep "^$h#" $P/ctl.fa.fai | cut -f1 > $U/$n.q.txt; grep -v "^$h#" $P/ctl.fa.fai | cut -f1 > $U/$n.r.txt
  taskset -c $CPU $Y/impg-9d150ec/target/release/impg untangle -a $D/aln/alignments.paf --sequence-files $P/ctl.fa -i $L/ctl.impg -Q $U/$n.q.txt -R $U/$n.r.txt -w 1k -n 0 -t 32 > $U/$n.bedpe 2> $U/$n.log
  log "$h $(wc -l < $U/$n.bedpe) rows"
done
run() { local n=$1 u=$2 cfg=$3 min=$4 mar=$5
  taskset -c $CPU /usr/bin/python3 -I $S/17-opt-grid.py --panel ctl --untangle $u --untangle-name $n --species $P/ctl.species.tsv --fai $P/ctl.fa.fai --clades $S/clades.tsv --projection $C/recall.projection.tsv --ais $S/ais_expected.tsv --endcalls $S/endcalls.tsv --runs $O/published/intervals_hom.tsv --queries AHL#0,AIE#0,AVB#0,CPG_1a#0 --minlens $min --margins $mar --out $L/$n.grid.tsv --dump $cfg > $L/$n.kept.tsv 2> $L/$n.dump.log
  [ -s $L/$n.kept.tsv ]
  /usr/bin/python3 -I $S/33-runscore.py $O/published/confirmed/intervals_hom.tsv $P/ctl.fa.fai $L/$n.missed.tsv $L/$n.kept.tsv > $L/$n.score.tsv 2> $L/$n.score.log; }
run rulec $D/untangle/ctl/w100/untangle clade,jaccard,best,none,0.0,0,0 0,250 0.0,0.05 &
run step07_all $U all,jaccard,best,none,0.1,5000,10000 10000 0.1 &
run step07_clade $U clade,jaccard,best,none,0.1,5000,10000 10000 0.1 &
wait %1; wait %2; wait %3
for n in rulec step07_all step07_clade; do echo "$n $(tail -1 $L/$n.score.tsv)"; done | tee $L/summary.txt
touch $N/05.done; log done
