#!/usr/bin/env bash
# refine: cached full CIGARs (impg-tpaoff) against borders (impg-tpaedge2). HPRC part on octopus09, yeast part on octopus10. Usage: 08-refine.sh hprc|yeast
set -euo pipefail
B=/scratch/guarracino/tmp/impg-paper
c() { local n=$1 b s rc; shift; for b in tpaoff tpaedge2; do s=$(date +%s.%N); rc=0; timeout 250 /moosefs/guarracino/tools/impg-$b/impg refine "$@" -t 4 -v 0 > r/$n.$b.out 2> r/$n.$b.err || rc=$?; echo -e "$n\t$b\t$rc\t$(wc -l < r/$n.$b.out)\t$(md5sum < r/$n.$b.out | cut -c1-12)\t$(echo "$(date +%s.%N) - $s" | bc)"; done; }
if [ $1 = hprc ]; then R=$B/hprc-index; cd $R/tpaedge; mkdir -p r
  for id in 10000_000 10000_001 10000_002 100000_000 100000_002 100000_003 1000000_000 1000000_001; do r=$(awk -F'\t' -v i=$id '$1==i{print $3":"$4"-"$5}' $R/lists/regions.tsv)
    c $id -i $R/tpaoff/idx/after.t48.impg --alignment-list $R/tpaoff/lists/tpa.txt --sequence-list $R/lists/fa.txt -r $r -d 10k & done; wait
else cd $B/tpaedge-y12; mkdir -p r
  awk 'BEGIN{srand(1)} {n=split($0,f,"\t"); print}' in/y12.tiles.bed | shuf -n 20 --random-source=in/yeast12.fa.fai > r/20.bed
  for a in y12.fastga.tpa y12.wfmash.tpa y12.fastga.1aln y12.wfmash.1aln; do c $a.cand -a in/$a -i tpaoff.$a.impg --sequence-files in/yeast12.fa -b in/y12.candidates.bed -d 10k & c $a.tiles20 -a in/$a -i tpaoff.$a.impg --sequence-files in/yeast12.fa -b r/20.bed -d 10k & done; wait; fi
