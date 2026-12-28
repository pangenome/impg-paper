#!/bin/bash
# Scans of one person: whole assemblies (hap1+hap2, unassigned contigs apart) for the targets (asm) for the 31-mers of the reads with differences (foreign) or for the 31-mers of whyreads_shared.py (shared), or the whole read set (reads). whyreads_scan.sh asm|foreign|shared|reads PERSON THREADS
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/why-reads/whyreads_env.sh
M=/moosefs/guarracino/impg-paper; H=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human; mode=$1; s=$2; t=$3; d=target; o=scan; case $mode in foreign|shared) d=$mode; o=$mode;; esac; mkdir -p $o
echo "[$(date '+%F %T %Z')] $mode $s start"
if [ "$mode" != reads ]; then
  n=0; h=$(ls $H/download/asm/${s}_[mp]at_hprc_r2_v1.*.fa.gz 2> /dev/null || [ $? = 2 ]); if [ -n "$h" ]; then [ "$(wc -w <<< "$h")" -eq 2 ]; $T ./whyreads_scan fasta 1 $d/$s $o/$s.hprc $h; n=1; fi
  a=$M/genotype-human-sv/asm/$s.vrk-ps-sseq.asm
  if [ -e "$a-hap1.fasta.gz" ]; then $T ./whyreads_scan fasta 1 $d/$s $o/$s.hgsvc "$a-hap1.fasta.gz" "$a-hap2.fasta.gz"; $T ./whyreads_scan fasta 1 $d/$s $o/$s.unassigned "$a-unassigned.fasta.gz"; n=1; fi
  [ $n = 1 ] || { echo "no assembly of $s"; exit 1; }
else
  f=$M/genotype-human-sv/cram/$s.final.cram; [ -e "$f" ] || f=$M/genotype-human-cross/cram/$s.final.cram
  [ "$s" != NA24385 ] || f=$M/genotype-human-sv/reads/NA24385/realigned.bam   # no CRAM: every read of the SRA run was realigned
  $T ./whyreads_scan reads "$t" target/$s scan/$s.full "$f" $H/download/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa
fi
echo 0 > $o/$s.$mode.done; echo "[$(date '+%F %T %Z')] $mode $s end"
