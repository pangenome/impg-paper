#!/usr/bin/env bash
# Why do SYNG and the PAF disagree? For each region of out/regions.bed, refine without extension (--max-extension 0) on
# the whole region, on its first 2 kb (left edge) and on its last 2 kb (right edge), on the SYNG index and on the PAF
# (7 S. cerevisiae haplotypes), and list the haplotypes that span each window.
# A haplotype that spans both edge windows but not the whole region breaks inside it; one that misses an edge window
# has no homolog chain reaching that edge.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
O=$W/out/edges; mkdir -p $O
awk -v OFS='\t' '{print $1, $2, $3, $4 ".full"; print $1, $2, ($2 + 2000 < $3 ? $2 + 2000 : $3), $4 ".left"; print $1, ($3 - 2000 > $2 ? $3 - 2000 : $2), $3, $4 ".right"}' $W/out/regions.bed > $O/windows.bed
log "start edges: $(wc -l < $O/windows.bed) windows"
common=(-b $O/windows.bed -d $D --pansn-mode haplotype --max-extension 0 -t $THREADS)
taskset -c $CORES $FIX refine -a $SYNG --sequence-files $SFA --syng-max-chain-gap $GAP "${common[@]}" --support-output $O/syng.support.bed > $O/syng.tsv 2> $O/syng.err
taskset -c $CORES $FIX refine -a $PAF -i $IDX --sequence-files $FA --subset-sequence-list $CER "${common[@]}" --support-output $O/paf.cer.support.bed > $O/paf.cer.tsv 2> $O/paf.cer.err
for r in syng paf.cer; do
  awk -F'\t' -v OFS='\t' '{split($1, a, "#"); h[$4] = h[$4] (h[$4] ? "," : "") a[1] "#" a[2]} END {for (w in h) print w, h[w]}' $O/$r.support.bed | sort > $O/$r.haps.tsv
done
join -t$'\t' -a1 -a2 -e - -o 0,1.2,2.2 $O/syng.haps.tsv $O/paf.cer.haps.tsv > $O/haps.tsv
log "end edges: $(wc -l < $O/haps.tsv) windows with support in at least one run"
