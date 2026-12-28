#!/usr/bin/env bash
# k-mers of one person: in the assemblies, in the recruited reads, in the whole read set. chk_scan.sh PERSON asm|fasta|reads THREADS
set -euxo pipefail
s=$1; W0=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new; O=$W0/why-reads-check/scan; M=/moosefs/guarracino/impg-paper; H=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human; X=$W0/why-reads-check/chk_scan3
[ -s "$O/$s.$2.done" ] && exit 0
date
case $2 in
asm) if ls "$H"/download/asm/"$s"_[mp]at_hprc_r2_v1.*.fa.gz; then $X "$O/$s.targets" "$O/$s.regions" "$O/$s.asm.hprc" asm "$H"/download/asm/"$s"_[mp]at_hprc_r2_v1.*.fa.gz; fi
     if [ -e "$M/genotype-human-sv/asm/$s.vrk-ps-sseq.asm-hap1.fasta.gz" ]; then $X "$O/$s.targets" "$O/$s.regions" "$O/$s.asm.hgsvc" asm "$M/genotype-human-sv/asm/$s".vrk-ps-sseq.asm-hap[12].fasta.gz; $X "$O/$s.targets" "$O/$s.regions" "$O/$s.asm.unassigned" asm "$M/genotype-human-sv/asm/$s.vrk-ps-sseq.asm-unassigned.fasta.gz"; fi ;;
fasta) $X "$O/$s.targets" "$O/$s.regions" "$O/$s.recruited" fasta "$O/$s.list" ;;
reads) shopt -s nullglob; a=("$O/$s".asm.hprc* "$O/$s".asm.hgsvc*); [ ${#a[@]} -gt 0 ]; f=$M/genotype-human-sv/cram/$s.final.cram; [ -e "$f" ] || f=$M/genotype-human-cross/cram/$s.final.cram; [ -e "$f" ] || { [ "$s" = NA24385 ]; f=$M/genotype-human-sv/reads/NA24385/realigned.bam; }
     $X "$O/$s.targets" "$O/$s.regions" "$O/$s.whole" reads "$f" "$H/download/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa" "$3" "${a[@]}" ;;
esac
date; echo 0 > "$O/$s.$2.done"
