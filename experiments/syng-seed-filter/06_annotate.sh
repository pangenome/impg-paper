#!/usr/bin/env bash
# Align S288C#0 to SGD R64-4-1 and annotate dropped syncmer nodes with R64 repeat features.
set -euxo pipefail
W=/tmp/impg-paper/seedfilter
MM2=/gnu/store/7xpn4bkg6jknk3mzdk0alkrxz5i40j8c-minimap2-2.24/bin/minimap2
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
cd $W/sgd
zcat saccharomyces_cerevisiae.gff.gz | grep -E '^#!(assembly|date-produced)'
md5sum saccharomyces_cerevisiae.gff.gz
zcat saccharomyces_cerevisiae.gff.gz | sed -n '/^##FASTA/,$p' | tail -n +2 > r64.fa
grep -c '^>' r64.fa
awk '/^>/{keep = ($1 ~ /^>S288C#0#/)} keep' $W/data/yeast11.fa > s288c0.fa
grep -c '^>' s288c0.fa
log "minimap2 start"
$MM2 --version
$MM2 -x asm5 -c --eqx -t 8 r64.fa s288c0.fa > s288c0_vs_r64.paf
grep -P '\ttp:A:P\t' s288c0_vs_r64.paf | awk '{q[$1]+=$4-$3; split($1,a,"#"); if (a[3]=="chrMT") a[3]="chrmt"; if (a[3]==$6) same[$1]+=$4-$3} END{for (k in q) print k, q[k], same[k]}' | sort
log "minimap2 end"
python3 -I $W/scripts/06_annotate.py $W/a/dropped_nodes.tsv $W/data/yeast11.fa $W/sgd/saccharomyces_cerevisiae.gff.gz $W/sgd/s288c0_vs_r64.paf $W/a/dropped_nodes.annot.tsv
log "done"
