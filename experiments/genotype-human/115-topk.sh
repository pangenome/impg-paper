#!/usr/bin/env bash
# `impg genotype` on a SYNG index: all candidates (--candidate-top-k 0) against the best 200, in the 5 human regions with more than 200 candidates (1 CMRG, 4 SV), 64 HGSVC people, 30X.
#   push     lambda01: binary to M
#   submit   octopus01: one job per region on tux06
#   task T C REGION   T = cmrg | sv
#   compare  calls that differ
set -euxo pipefail
R=/moosefs/guarracino/impg-paper; M=$R/genotype-human-onecmd; H=$R/genotype-human-holdout/lib; W=/scratch/guarracino/tmp/impg-paper/topk
REG="cmrg:chr1:grch38#1#chr1:161649046-161681047 sv:chr1:grch38#1#chr1:248419265-248732257 sv:chr11:grch38#1#chr11:89797526-90189336 sv:chr15:grch38#1#chr15:84069272-84428216 sv:chr17:grch38#1#chr17:43136966-43423832"
case $1 in
push) mkdir -p $M/logs $M/scripts $M/topk; cp /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/onecmd/T/target/release/impg $M/new; cp $0 $M/scripts/; md5sum $M/new;;
submit) for x in $REG; do t=${x%%:*}; y=${x#*:}; sbatch --parsable -p tux -w tux06 -c 12 --mem 50G -t 6:00:00 -J topk.$t.${y%%:*} -o $M/logs/topk.$t.${y%%:*}.log --wrap "bash $M/scripts/115-topk.sh task $t ${y%%:*} '${y#*:}'"; done;;
task) export T=$2 C=$3 REGION=$4 M W R; case $T in cmrg) export Q=$R/genotype-human-cross/cmrg-hgsvc;; sv) export Q=$R/genotype-human-sv;; esac
  export A=$R/genotype-human-new/cmrg-new/graphs/syng/$C/panel L=$Q/out/tux07/run/syng/$C; mkdir -p $W/$T.$C $M/topk/$T.$C; cp $M/new $W/$T.$C/impg
  printf '#!/bin/bash\nexec singularity -s exec -B /scratch -B /moosefs /scratch/guarracino/tmp/impg-paper/fair-tux/ubuntu2404 env LD_LIBRARY_PATH=%s PATH=/usr/bin:/bin %s "$@"\n' $H $W/$T.$C/impg > $W/$T.$C/wrap; chmod +x $W/$T.$C/wrap; hostname; $W/$T.$C/wrap --version
  ls $L/*.reads.list | xargs -P 3 -I{} bash -c 'set -euo pipefail; s=$(basename {} .reads.list); d=$W/$T.$C; o=$M/topk/$T.$C; [ ! -s $o/$s.done ] || exit 0
    sed "s|.*/|$Q/recruit/$s/|" {} | xargs zcat | awk "/^>/ {h = \$0; next} {k = h \"\t\" \$0; if (!(k in seen)) {seen[k] = 1; print h; print \$0}}" > $d/$s.fa
    $d/wrap map -a $A -q $d/$s.fa -o proj -O $d/$s.proj -t 4 2> $o/$s.map.log
    for k in 200 0; do /usr/bin/time -f "%e s %M KiB" $d/wrap genotype -a $A --proj $d/$s.proj -r "$REGION" --candidate-top-k $k -t 4 -O $o/$s.$k.tsv 2> $o/$s.$k.log; done
    rm $d/$s.fa $d/$s.proj/manifest.json $d/$s.proj/sample.pack $d/$s.proj/reads.gaf.zst; rmdir $d/$s.proj; echo 0 > $o/$s.done'
  echo "end $T $C $(ls $M/topk/$T.$C/*.done | wc -l)";;
compare) for d in $M/topk/*/; do n=0; x=0; for f in $d*.200.tsv; do n=$((n+1)); cmp -s <(grep -v '^#' $f) <(grep -v '^#' ${f%.200.tsv}.0.tsv) || { x=$((x+1)); echo "$(basename $d) $(basename $f .200.tsv) $(grep -v '^#' $f | cut -f8,10) -> $(grep -v '^#' ${f%.200.tsv}.0.tsv | cut -f8,10)"; }; done; echo "$(basename $d): $x of $n calls differ"; done;;
esac
