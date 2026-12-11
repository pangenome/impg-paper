#!/bin/bash
# Per-assembly truth from markers, independent of the caller: DBVPG6765#0 vs CBS432#0 mismatches genome-wide, the base each
# Alpechin haplotype carries at them, S. paradoxus runs by the D'Angiolo rule, then the callers scored against these runs.
# Usage: 31-pertruth.sh   (output in $W/opt/pertruth)
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
O=$W/opt/pertruth; mkdir -p $O
FA=$W/opt/panels/ctl/ctl.fa
log "start: per-assembly truth, input $FA"
grep '^DBVPG6765#0#' $FA.fai | cut -f1 | grep -v chrMT > $O/DBVPG6765.names
samtools faidx $FA -r $O/DBVPG6765.names > $O/DBVPG6765.fa
for h in CBS432 AHL AIE AVB CPG_1a; do
  if [ -s $W/opt/markers/$h.fa ]; then ln -sfn $W/opt/markers/$h.fa $O/$h.fa; else grep "^$h#0#" $FA.fai | cut -f1 > $O/$h.names; samtools faidx $FA -r $O/$h.names > $O/$h.fa; fi
  log "minimap2 asm20 DBVPG6765#0 (16 nuclear contigs) -> $h#0"
  minimap2 -t $T -cx asm20 --cs $O/$h.fa $O/DBVPG6765.fa > $O/$h.paf 2> $O/$h.minimap2.log
  log "$h: $(wc -l < $O/$h.paf) PAF records, $(awk '$0~/tp:A:P/' $O/$h.paf | wc -l) primary"
done
$PY -I $S/31-pertruth.py $O $S/alpechin_dangiolo2020_table3.tsv $S/dangiolo2020_fig1b_carriers.tsv \
  $W/opt/detect/missed/best_bp/kept.tsv $W/opt/detect/missed/balanced/kept.tsv $W/opt/panels/ctl/ctl.fa.fai > $O/pertruth.log 2>&1
cat $O/pertruth.log >&2
log "end"
