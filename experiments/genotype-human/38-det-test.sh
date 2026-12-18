#!/usr/bin/env bash
# impg query -o gfa reproducibility: runs, threads, --deterministic, engine; one region
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human; FA=$W/fair; B=$FA/impg-target/release/impg; R=$W/cosigt-run/results
r=${1:-chr15_41380371_41402519}; C=${r%%_*}; x=${r#*_}; ST=${x%_*}; EN=${x#*_}
D=$FA/det-test/$r; mkdir -p $D; cd $D
q() { # NAME THREADS EXTRA...
  local n=$1 t=$2; shift 2
  /usr/bin/time -f "$n\t%e\t%U\t%S\t%M" -a -o times.tsv taskset -c 128-$((127+t)) $B query -a $R/minimap2/$C/$C.paf.gz -i $FA/impg/$C/$C.impg -r "grch38#1#$C:$ST-$EN" --no-merge --exclude-bed $R/metadata/flagger/flagger_blacklist.bed --pair-merge 200000 --span-flanks 1000 --sequence-files $W/partitions/$C.fa.gz $W/graph-ref/$C.grch38.fa.gz -o gfa --force-large-region -O $n.gfa -t $t -v 1 "$@" > $n.log 2>&1
  python3 -I /home/guarracino/det-gfa_fp.py $n.gfa >> fp.txt
}
rm -f times.tsv fp.txt
for i in 1 2 3; do q t8.$i 8; done
for i in 1 2 3; do q t8det.$i 8 --deterministic; done
for i in 1 2; do q t1.$i 1; done
for i in 1 2; do q t8seqwish.$i 8 --gfa-engine seqwish; done
cat fp.txt; cat times.tsv
