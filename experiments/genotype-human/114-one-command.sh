#!/usr/bin/env bash
# One command `impg genotype` (new) against `genotype cos` of impg e311b66 (old) on the kept human inputs of the r461 runs (graphs, packs, GAFs on /moosefs), CMRG regions, 30X, lambda01.
#   graph ALN LANES   326 regions x 5 people, FastGA (impgd) or wfmash (impgw) graphs, nodes and edges, top 5 genotypes
#   table             files and rows that are equal
set -euxo pipefail
C=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp; M0=/moosefs/guarracino/impg-paper/genotype-human-rerun461; W=$C/onecmd/human; mkdir -p $W
export OLD=$C/idxsize/A/target/release/impg NEW=$C/onecmd/T/target/release/impg LD_LIBRARY_PATH=/mnt/nvme3n1/guarracino/impg-paper/yeast235/deps/prefix/lib
# data rows without what only one of the two tables has: rank, method, ploidy, similarity, qv, haplotypes, regions, anchors, spans
norm() { awk -F'\t' -v OFS='\t' '/^#/ {next} NF == 12 {print $1,$2,$3,$4,$5,$9,$10,$11,$12; next} {print $1,$6,$7,$8,$9,$10,$11,$12,$13}' $1; }; export -f norm
case $1 in
graph)
  ALN=$2; export G=$M0/tux09/pilot/$ALN P=$M0/cnvar/graph.pilot O=$W/$ALN; [ $ALN = impgd ] || P=$P.$ALN; mkdir -p $O
  ls $P/run | taskset -c 64-127,192-255 nice -n 10 xargs -P $3 -I{} bash -c 'set -euo pipefail; r={}; D=$O/$r; [ ! -e $D/done ] || exit 0; mkdir -p $D; cd $D; : > check.tsv
    for g in $P/run/$r/*.gaf.gz; do s=$(basename $g .gaf.gz); zcat $G/$r/$s.pack.tsv.gz > $s.pack.tsv
      for m in edges nodes; do e=(--gaf $g); [ $m = edges ] || e=(); c=(-p $s.pack.tsv --ploidy 2 --top-n 5 --graph-contribution-model length-normalized -t 1)
        "$OLD" genotype cos --graph $G/$r/g.gfa "${c[@]}" "${e[@]}" > $s.$m.old 2> $s.$m.old.log; "$NEW" genotype -a $G/$r/g.gfa "${c[@]}" "${e[@]}" > $s.$m.new 2> $s.$m.new.log
        a=$(norm $s.$m.old | md5sum); b=$(norm $s.$m.new | md5sum); printf "%s\t%s\t%s\t%s\t%s\n" $r $s $m $(norm $s.$m.old | wc -l) $([ "$a" = "$b" ] && echo same || echo DIFFERENT) >> check.tsv
      done; rm $s.pack.tsv; done; echo 0 > done'
  echo "end graph $ALN $(ls $O/*/done | wc -l)";;
table) for a in impgd impgw; do cat $W/$a/*/check.tsv | awk -F'\t' -v a=$a '{n[$3" "$5]++; r[$3" "$5]+=$4} END {for (k in n) print a, k, n[k] " files", r[k] " rows"}'; done;;
esac
