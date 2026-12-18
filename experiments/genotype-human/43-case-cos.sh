#!/usr/bin/env bash
# Case regions where the FastGA graph path calls GRCh38 and the wfmash path calls the true pair (40-fastga-variants.sh question):
# rescore one sample on the fair-run graph of each tool (lambda01 fair/TOOL/REGION/g.gfa, copied to GDIR/TOOL/REGION/g.gfa)
# with the fair-run read steps, every haplotype pair (--top-n 4000) and three node masks: cosigt (fair run), repeat, none.
# tux node, cores 0-7 (NUMA node 0; the variant runs use 24-39,72-87). Usage: 43-case-cos.sh GDIR SAMPLE REGION TOOL...
set -euxo pipefail
L=/scratch/guarracino/tmp/impg-paper/fair-tux; R=$L/in/cosigt-run/results; B=$L/wrap/impg; S=$L/scripts
G=$1; s=$2; r=$3; shift 3; C=${r%%_*}
for t in "$@"; do
  O=$G/$t/$r; cd $O; python3 -I $S/gfa_paths.py g.gfa > paths.fa; taskset -c 0-7 $L/wrap/bwa-mem2 index -p paths.fa paths.fa > bwa_index.log 2>&1
  zcat $R/samtools/fasta/$s/$C/$r/$r.mapped.fasta.gz $R/kfilt/$s/$C/$r/$r.unmapped.fasta.gz | taskset -c 0-7 $L/wrap/bwa-mem2 mem -t 8 -p -h 10000 -c 500 paths.fa /dev/stdin 2> $s.bwa.log | taskset -c 0-7 $L/wrap/gfainject --gfa g.gfa --sam - --alt-hits 10000 > $s.gaf 2> $s.gfainject.log
  taskset -c 0-7 $B project --gfa g.gfa --gaf $s.gaf --graph-contribution-model length-normalized --weight-queries -o pack-tsv -O $s.pack.tsv -t 8 > $s.project.log 2>&1
  for m in cosigt repeat none; do
    taskset -c 0-7 $B genotype cos --graph g.gfa -p $s.pack.tsv --ploidy 2 --top-n 4000 --graph-contribution-model length-normalized --node-mask $m -t 8 > $s.$m.cos.tsv 2> $s.$m.cos.log
    echo "[$(date -Is)] $t $r $s mask $m: $(grep -vc '^#' $s.$m.cos.tsv) pairs, top: $(grep -v '^#' $s.$m.cos.tsv | head -1 | cut -f4,9)" >&2
  done
  rm -f $s.gaf paths.fa.*
done
