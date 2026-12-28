#!/usr/bin/env bash
# Which regions of the human tests have panel haplotypes divided over contigs. One person per chromosome, --ploidy 1 --top-n: one row per candidate, contigs of a divided haplotype joined by ';'.
# Then regions.py lists the regions where two versions give another row (candidates or similarity). Usage: human-regions.sh task V1,V2 I/N (Slurm, N nodes, I from 0) | one VARIANT SET CHR
set -euo pipefail
export P=/moosefs/guarracino/impg-paper M=/moosefs/guarracino/tmp/impg-paper/contigs
case $1 in
task) date; hostname; mkdir -p $M/scan; for v in ${2//,/ }; do for s in cmrg.hprc cmrg.hgsvc sv.hprc sv.hgsvc; do for i in $(seq 22); do echo "$v $s chr$i"; done; done; done | awk -v i=${3%/*} -v n=${3#*/} 'NR % n == i' > $M/scan/jobs.${3%/*}
  xargs -a $M/scan/jobs.${3%/*} -P 12 -L 1 bash $M/human-regions.sh one; date;;
one) v=$2 s=$3 c=$4; X=$P/genotype-human-cross; N=$P/genotype-human-new
  case $s in cmrg.hprc) I=$N/cmrg-hprc; K=$P/genotype-human-full38/tux09;; cmrg.hgsvc) I=$N/cmrg-new; K=$X/cmrg-hgsvc/out/tux07;; sv.hprc) I=$N/sv-new; K=$X/sv-hprc/out/tux07;; sv.hgsvc) I=$N/cmrg-new; K=$P/genotype-human-sv/out/tux07;; esac
  case $s in cmrg*) B=$N/scripts/resources/cmrgs_refined.hprcy1.bed;; *) B=$N/scripts/resources/svs/svs_refined.hgsvcv3.bed;; esac
  o=$M/scan/$v.$s.$c; awk -F'\t' -v OFS='\t' -v c=$c '$1 == c {print "grch38#1#" $1, $2, $3, $1 "_" $2 "_" $3}' $B > $o.bed; [ -s $o.bed ] || { echo none > $o.done; exit 0; }
  pack=$(find $K/run/syng/$c -name '*.pack' | sort | sed -n 1p)
  r=0; singularity -s exec -B /moosefs $P/genotype-above-2x/features-syng/soft/ubuntu2404 env LD_LIBRARY_PATH=$P/genotype-human-holdout/lib $M/bin/$v/impg genotype -a $I/graphs/syng/$c/panel -p $pack --target-bed $o.bed --ploidy 1 --top-n 1000000 -t 4 -O $o.tsv > $o.log 2>&1 || r=$?
  echo $r > $o.done;;
esac
