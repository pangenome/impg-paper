#!/bin/bash
# D'Angiolo-style markers for the 114 Table 3 segments: SNVs between DBVPG6765#0 and CBS432#0 (the two assemblies D'Angiolo used),
# and the allele each Alpechin haplotype carries at them. Each segment +-5 kb of DBVPG6765#0 is mapped with minimap2 asm20 to
# CBS432#0 and to each Alpechin haplotype, which also tests the coordinate transfer (flanks collinear with the segment).
# Usage: 30-markers.sh   (output in $W/opt/markers)
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
O=$W/opt/markers; mkdir -p $O
FA=$W/opt/panels/ctl/ctl.fa
log "start: markers, input $FA, $S/alpechin_dangiolo2020_table3.tsv"
awk -F'\t' -v OFS='\t' 'NR==FNR{len[$1]=$2; next} FNR>1{c="DBVPG6765#0#chr"$2; s=$5-5000; if(s<0)s=0; e=$6+5000; if(e>len[c])e=len[c]; print c":"s+1"-"e, $1}' $FA.fai $S/alpechin_dangiolo2020_table3.tsv > $O/queries.tsv
log "$(wc -l < $O/queries.tsv) query regions (segment +-5 kb, clipped to the contig)"
: > $O/queries.fa
while IFS=$'\t' read -r r id; do samtools faidx $FA "$r" | sed "1s/.*/>$id $r/" >> $O/queries.fa; done < $O/queries.tsv
for h in CBS432 AHL AIE AVB CPG_1a; do
  grep "^$h#0#" $FA.fai | cut -f1 > $O/$h.names
  samtools faidx $FA -r $O/$h.names > $O/$h.fa
  log "minimap2 asm20 queries -> $h#0 ($(wc -l < $O/$h.names) contigs)"
  minimap2 -t $T -cx asm20 --cs -N 5 $O/$h.fa $O/queries.fa > $O/$h.paf 2> $O/$h.minimap2.log
  log "$h: $(wc -l < $O/$h.paf) PAF records"
done
$PY -I $S/30-markers.py $O $S/alpechin_dangiolo2020_table3.tsv $W/recall.projection.tsv > $O/markers.tsv 2> $O/markers.log
cat $O/markers.log >&2
log "end"
