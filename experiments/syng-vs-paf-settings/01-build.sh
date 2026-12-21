#!/usr/bin/env bash
# Inputs: SYNG index of sub48 (impg syng, as yeast235/04-syng.sh), the truth alignments (minimap2 -x asm20 -c, the 16 S288C#0
# nuclear chromosomes as query onto each of the 47 other haplotypes), and SGD R64 onto S288C#0 (asm5) to place the genes.
# Usage: 01-build.sh   (on lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
log "start build: impg $IMPG ($($IMPG --version)), minimap2 $($MM2 --version), FA $FA ($(wc -l < $FA.fai) contigs), cores $CORES"
[ "$(git -C $Y/impg-$SHA rev-parse --short=7 HEAD)" = $SHA ]; [ -z "$(git -C $Y/impg-$SHA status --porcelain --untracked-files=no)" ]
# 1. SYNG index
if [ ! -s $SYNG.1gbwt ]; then
  /usr/bin/time -f '%e\t%U\t%M' -o $W/syng/time.tsv taskset -c $CORES $IMPG syng -f $FA -o $SYNG -t $T -v 1 > $W/syng/build.log 2>&1
fi
log "SYNG: $(ls -la $W/syng | tr -s ' ' | cut -d' ' -f5,9 | paste -sd' '), time $(cat $W/syng/time.tsv)"
# 2. per-haplotype FASTA
cut -f1 $FA.fai | awk -F'#' '{print $1"#"$2}' | sort -u > $W/hap/haplotypes.txt
[ "$(wc -l < $W/hap/haplotypes.txt)" = 48 ]
grep "^$REF#" $FA.fai | cut -f1 | grep -v '#chrMT$' > $W/hap/ref.contigs.txt
[ "$(wc -l < $W/hap/ref.contigs.txt)" = 16 ]
samtools faidx $FA -r $W/hap/ref.contigs.txt > $W/hap/$REF.fa
for h in $(grep -vx $REF $W/hap/haplotypes.txt); do
  [ -s $W/hap/$h.fa ] || samtools faidx $FA -r <(cut -f1 $FA.fai | grep "^$h#") > $W/hap/$h.fa
done
# 3. truth alignments: S288C#0 chromosomes (query) onto each haplotype (target)
grep -vx $REF $W/hap/haplotypes.txt | taskset -c $CORES xargs -P 8 -I{} sh -c \
  "[ -s $W/truth/{}.paf ] || { $MM2 -x asm20 -c -t 4 $W/hap/{}.fa $W/hap/$REF.fa > $W/truth/{}.paf.tmp 2> $W/truth/{}.log && mv $W/truth/{}.paf.tmp $W/truth/{}.paf; }"
for h in $(grep -vx $REF $W/hap/haplotypes.txt); do
  log "truth $h: $(wc -l < $W/truth/$h.paf) records, $(awk '$0 ~ /tp:A:P/ {s += $4 - $3} END {print s + 0}' $W/truth/$h.paf) S288C bp in primary records"
done
# 4. SGD R64 chromosomes onto S288C#0
zcat $SGD | sed -n '/^##FASTA/,$p' | tail -n +2 > $W/hap/r64.fa; samtools faidx $W/hap/r64.fa
$MM2 -x asm5 -c -t 8 $W/hap/$REF.fa $W/hap/r64.fa > $W/hap/r64.paf 2> $W/hap/r64.log
log "R64: $(cut -f1,2 $W/hap/r64.fa.fai | paste -sd' '), r64.paf $(wc -l < $W/hap/r64.paf) records"
log "end build"
