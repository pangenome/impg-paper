#!/usr/bin/env bash
# Which alignment is nearer to the truth, the common one or the best one of the pair? Simulated regions with a known alignment (28-truth.py), 12 per set: regions of 4 and 10 kb,
# half and twice as many gaps, nearer far species, and long gaps between the S. cerevisiae-like sequences. Usage: 28-truth.sh PROCESSES; one region: 28-truth.sh one SET SEED LENGTH GAP FAR LONG
set -euxo pipefail
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
O=$L/truth
if [ $1 = one ]; then
  d=$O/$2/$3; mkdir -p $d; cd $d; $PY $W/scripts/28-truth.py make $d $4 $3 $5 $6 $7; samtools faidx sim.fa
  $IMPG index -a sim.paf -i sim.impg --sequence-files sim.fa -t 1 2> index.log; r=C0#0#chr1:0-$(awk '$1 == "C0#0#chr1" {print $2}' sim.fa.fai); q="-a sim.paf -i sim.impg --sequence-files sim.fa -r $r -d $D -t 1"
  $IMPG similarity $q --gfa-engine poa > ind.tsv 2> ind.log; $IMPG query $q -o maf --force-large-region > sim.maf 2> maf.log
  echo -e "$2.$3\t$d/sim.maf" | $W/bin/pairs 1 > pairs.tsv 2> pairs.log; exit
fi
log "start on $(hostname)"; mkdir -p $O
for s in "4kb 4000 1 .13 0" "10kb 10000 1 .13 0" "10kb.half_the_gaps 10000 .5 .13 0" "10kb.twice_the_gaps 10000 2 .13 0" "10kb.nearer_far_species 10000 1 .08 0" "10kb.long_gaps 10000 1 .13 1"; do read -r n x <<< "$s"; for k in $(seq 12); do echo "$n $k $x"; done; done > $O/list
timed truth xargs -P $1 -L 1 bash $W/scripts/28-truth.sh one < $O/list
$PY $W/scripts/28-truth.py check $O $W/tables/b.truth.tsv; log done
