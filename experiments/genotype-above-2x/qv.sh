#!/usr/bin/env bash
# QV of every panel sequence against every true haplotype, for the six pairs of panel and people. Usage: qv.sh submit | qv.sh task SET PART PARTS [REGION...]
set -euxo pipefail
G=/moosefs/guarracino/impg-paper/genotype-above-2x; X=/moosefs/guarracino/impg-paper; S=$X/genotype-human-new/scripts/resources
if [ $1 = submit ]; then for s in cmrg-hprc:4 cmrg-hgsvc:4 cmrg-new:4 sv-hprc:4 sv-new:8 sv-hgsvc:8; do n=${s#*:}; s=${s%:*}
  sbatch --parsable -p tux -x tux09 -c 48 --mem 150G -t 12:00:00 -J qv.$s -a 0-$((n - 1)) -o $G/logs/qv.$s.%a.log --wrap "bash $G/scripts/qv.sh task $s \$SLURM_ARRAY_TASK_ID $n"; done; exit; fi
s=$2; part=$3; parts=$4; shift 4
A=$G/in/cmrg-hprc.fasta/getfasta; B=$X/genotype-human-cross/cmrg-hgsvc/cosigt-run/results/bedtools/getfasta; C=$X/genotype-human-cross/sv-hprc/cosigt-run/results/bedtools/getfasta; D=$X/genotype-human-sv/cosigt-run/results/bedtools/getfasta
case $s in cmrg-hprc) P=$A T=$A;; cmrg-hgsvc) P=$B T=$B;; cmrg-new) P=$B T=$A;; sv-hprc) P=$C T=$C;; sv-new) P=$C T=$D;; sv-hgsvc) P=$D T=$D;; esac
case $s in cmrg-*) bed=$S/cmrgs_refined.hprcy1.bed;; *) bed=$S/svs/svs_refined.hgsvcv3.bed;; esac
$G/env/bin/python $G/scripts/qvmatrix.py $P $T $bed ${OUT:-$G/qv/$s} ${NP:-48} $part $parts "$@"
