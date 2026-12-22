#!/usr/bin/env bash
# octopus10: which step of the default filter removes the Ty copies. Tiles projected through the unfiltered FastGA alignments, then two more alignments:
# only the 1:1 step (--scaffold-jump 0) and only the scaffold step (--num-mappings many:many).
set -euxo pipefail
W=/scratch/guarracino/tmp/impg-paper/ty48; H=/moosefs/guarracino/tools/impg-main-e6a5f90; M=/moosefs/guarracino/tmp/impg-paper/ty48; cd $W; mkdir -p tmp
export PATH=$H:$PATH LD_LIBRARY_PATH=/moosefs/guarracino/tmp/impg-paper/paper-placeholders/deps-lib XDG_CACHE_HOME=$W/xdg
cp $M/out/repeats.bed .
awk -F'\t' 'index($1, "S288C#0#") == 1 && $1 !~ /#chrMT$/ { for (s = 0; s < $2; s += 100000) { e = s + 100000 < $2 ? s + 100000 : $2; print $1 ":" s "-" e "\t" $1 "\t" s "\t" e "\ttile" } }' sub48.fa.fai > windows.tsv
proj() { export M_=$1; mkdir -p proj/$1; impg index -a $1/alignments.paf -i $1.impg -t 20 2> $1.index.err
  awk '{print NR-1 "\t" $1}' windows.tsv | xargs -P 20 -L1 bash -c 'impg query -a $M_/alignments.paf -i $M_.impg -r "$1" -d 0 -o bed -t 1 --sequence-files sub48.fa > proj/$M_/$0.bed 2> proj/$M_/$0.err || { echo "failed $M_ $0"; exit 255; }'
  python3 -I $M/scripts/classify_rows.py windows.tsv repeats.bed $M/../quickcheck/ref/sgd/saccharomyces_cerevisiae.gff.gz $M/out/s288c0_vs_r64.paf proj/$1 $1 rows.$1.tsv; }
proj raw & P=$!
impg align --sequence-files sub48.fa --format paf --aligner fastga --sparsify none --scaffold-jump 0 -o only1to1 --temp-dir tmp -t 20 -v 2
impg align --sequence-files sub48.fa --format paf --aligner fastga --sparsify none --num-mappings many:many -o onlyscaffold --temp-dir tmp -t 20 -v 2
wait $P; proj only1to1; proj onlyscaffold
python3 -I 03-unique.py repeats.bed raw=rows.raw.tsv only1to1=rows.only1to1.tsv onlyscaffold=rows.onlyscaffold.tsv > unique.stages.tsv
for m in only1to1 onlyscaffold; do python3 -I 04-filter.py raw/alignments.paf $m/alignments.paf repeats.bed | sed "s/^/$m\t/"; done > filter.stages.tsv
cat unique.stages.tsv filter.stages.tsv; echo ok > stages.done
