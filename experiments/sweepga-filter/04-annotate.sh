#!/usr/bin/env bash
# Annotate repeat copies (Ty, LTR, Y', X, telomeric repeat, tRNA) on all 11 yeast11 haplotypes by mapping the SGD R64 feature sequences with minimap2.
set -euxo pipefail
W=/tmp/impg-paper/sweepga-filter
MM2=/gnu/store/7xpn4bkg6jknk3mzdk0alkrxz5i40j8c-minimap2-2.24/bin/minimap2
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
mkdir -p $W/annot; cd $W/annot
cp /tmp/impg-paper/seedfilter/sgd/saccharomyces_cerevisiae.gff.gz /tmp/impg-paper/seedfilter/sgd/s288c0_vs_r64.paf .
md5sum saccharomyces_cerevisiae.gff.gz s288c0_vs_r64.paf
zcat saccharomyces_cerevisiae.gff.gz | grep -E '^#!(assembly|date-produced)'
python3 -I $W/scripts/features.py saccharomyces_cerevisiae.gff.gz r64_repeats.fa r64_repeats.bed
$MM2 --version
log "minimap2 start"
$MM2 -c -x asm20 -k 13 -w 5 -m 20 -s 30 -N 5000 -p 0.01 -f 20000 --secondary=yes -t 32 $W/input/yeast11.fa r64_repeats.fa > r64_repeats_vs_yeast11.paf
log "minimap2 end: $(wc -l < r64_repeats_vs_yeast11.paf) hits"
python3 -I $W/scripts/annotate.py r64_repeats_vs_yeast11.paf 0.5 0.8 yeast11_repeats.bed
cut -f4 yeast11_repeats.bed | sort | uniq -c
awk -F'\t' '{split($1,a,"#"); h=a[1]"#"a[2]; n[h"\t"$4]++} END{for (k in n) print k"\t"n[k]}' yeast11_repeats.bed | sort > yeast11_repeats.per_hap.tsv
cat yeast11_repeats.per_hap.tsv
touch $W/annot.done
log done
