#!/usr/bin/env bash
# cost of impg query --deterministic at -t 8 on 3 regions (fair-run query wall rank 163, 294, 326 of 326)
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human; FA=$W/fair; B=$FA/impg-target/release/impg; R=$W/cosigt-run/results
for r in chr12_6786858_6820799 chr3_195739705_195812134 chr2_950849_1367613; do
  C=${r%%_*}; x=${r#*_}; ST=${x%_*}; EN=${x#*_}; D=$FA/det-test/$r; mkdir -p $D; cd $D; rm -f times.tsv fp.txt
  for n in t8.1 t8det.1 t8.2 t8det.2; do
    e=""; case $n in t8det*) e=--deterministic;; esac
    /usr/bin/time -f "$r\t$n\t%e\t%U\t%S\t%M" -a -o times.tsv taskset -c 128-135 $B query -a $R/minimap2/$C/$C.paf.gz -i $FA/impg/$C/$C.impg -r "grch38#1#$C:$ST-$EN" --no-merge --exclude-bed $R/metadata/flagger/flagger_blacklist.bed --pair-merge 200000 --span-flanks 1000 --sequence-files $W/partitions/$C.fa.gz $W/graph-ref/$C.grch38.fa.gz -o gfa --force-large-region -O $n.gfa -t 8 -v 1 $e > $n.log 2>&1
    python3 -I /home/guarracino/det-gfa_fp.py $n.gfa >> fp.txt
  done
done
cat $FA/det-test/*/times.tsv $FA/det-test/*/fp.txt
