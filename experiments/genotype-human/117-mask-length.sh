#!/usr/bin/env bash
# Why SYNG loses with shorter syncmers: share of the candidate syncmers that the panel also carries outside the region (left out of the cosine), for syncmers of 63, 41 and 31 bases, 326 CMRG regions.
# The share does not depend on the reads, so one person is enough. `impg genotype` logs the number of nodes that are scored, with and without --keep-shared-nodes.
#   submit   octopus01: one job per length on the node that holds its index
#   task K   22 chromosomes, 2 at a time
#   table    region, length, nodes in all, nodes scored -> M/mask.tsv
set -euxo pipefail
R=/moosefs/guarracino/impg-paper; M=$R/genotype-human-syng-length; O=$R/genotype-human-onecmd; L=/scratch/guarracino/tmp/impg-paper/holdout; H=$R/genotype-human-holdout/lib
case $1 in
submit) mkdir -p $M/mask; cp $0 $M/scripts/; for x in 63:tux09 41:tux06 31:tux08; do sbatch --parsable -p tux -w ${x#*:} -c 8 --mem 60G -t 6:00:00 -J mask.${x%:*} -o $M/logs/mask.${x%:*}.log --wrap "bash $M/scripts/117-mask-length.sh task ${x%:*}"; done;;
task) K=$2; export N=$L/syng-length/$K/run/syng B=$L/mask.$K D=$M/mask/$K; [ $K != 63 ] || N=$L/r38/run/syng; mkdir -p $B $D; ls $N/chr21; cp $O/new $B/impg.bin
  printf '#!/bin/bash\nexec singularity -s exec -B /scratch -B /moosefs /scratch/guarracino/tmp/impg-paper/fair-tux/ubuntu2404 env LD_LIBRARY_PATH=%s PATH=/usr/bin:/bin %s "$@"\n' $H $B/impg.bin > $B/impg; chmod +x $B/impg
  ls -d $N/chr* | xargs -n 1 basename | xargs -P 2 -I{} bash -c 'set -euo pipefail; c={}; for m in keep mask; do o=(); [ $m = mask ] || o=(--keep-shared-nodes)
    $B/impg genotype -a $N/$c/panel -p $N/$c/HG00438.pack --target-bed $N/$c/targets.bed "${o[@]}" -t 4 -O $D/$c.$m.tsv 2> $D/$c.$m.log; done'
  echo "end $K $(ls $D/*.mask.tsv | wc -l)";;
table) cd $M/mask; for K in 63 41 31; do for m in keep mask; do cat $K/*.$m.log | grep "syncmer node weight" | sed -E "s/.*genotype\] ([^ ]+): syncmer.* over ([0-9]+) candidates, ([0-9]+) nodes.*/$K\t$m\t\1\t\2\t\3/"; done; done > ../mask.tsv; cut -f1,2 ../mask.tsv | sort | uniq -c;;
esac
