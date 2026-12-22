#!/usr/bin/env bash
# octopus09: alignments per region, by how many of their ends the region cuts, next to the border-only seconds of time.hprc.tsv
R=/scratch/guarracino/tmp/impg-paper/hprc-index; O=$R/tpaoff; cd $R/tpaedge/time
echo -e "region\talignments\tcut_2\tcut_1\tcut_0\tborder_only_s\tapprox_s"
cat 10000.tsv 100000.tsv 1000000.tsv 10000000.tsv | while read i a b c d e f; do
  read s z r < <(awk -F'\t' -v i=$i '$1==i{print $4,$5,$3":"$4"-"$5}' $R/lists/regions.tsv)
  /moosefs/guarracino/tools/impg-tpaedge3/impg query -i $O/idx/after.t48.impg --alignment-list $O/lists/tpa.txt -r $r --no-merge -o bedpe --approximate -t 1 -v 0 | awk -F'\t' -v s=$s -v z=$z -v i=$i -v d=$d -v f=$f '{n[($5<=s)+($6>=z)]++; t++} END{print i"\t"t"\t"n[2]+0"\t"n[1]+0"\t"n[0]+0"\t"d"\t"f}'
done
