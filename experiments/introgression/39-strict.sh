#!/bin/bash
# Strict markers (31-pertruth.py MODE strict): DBVPG6765#0 mapped with minimap2 asm20 to the 11 S. paradoxus haplotypes and to S288C#0
# and CPI_1c#0, then runs and scores as 31-pertruth.sh. Reuses DBVPG6765.fa and the CBS432 and Alpechin PAFs of $W/opt/pertruth.
# Usage: 39-strict.sh   (output in $W/opt/pertruth_strict)
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
O=$W/opt/pertruth_strict; mkdir -p $O
D=$W/opt/pertruth
FA=$W/opt/panels/ctl/ctl.fa
log "start: strict markers, out $O"
ln -sfn $D/DBVPG6765.fa $O/DBVPG6765.fa
for h in CBS432 AHL AIE AVB CPG_1a; do ln -sfn $D/$h.paf $O/$h.paf; done
for h in LL2011_012 LL2012_001 LL2012_016 MSH604 N44 R23 UFRJ50816 UWOPS919171 WX20 YPS138 S288C CPI_1c; do
  grep "^$h#0#" $FA.fai | cut -f1 > $O/$h.names
  samtools faidx $FA -r $O/$h.names > $O/$h.fa
  minimap2 -t $T -cx asm20 --cs $O/$h.fa $D/DBVPG6765.fa > $O/$h.paf 2> $O/$h.minimap2.log
  log "$h: $(wc -l < $O/$h.paf) PAF records"
done
$PY -I $S/31-pertruth.py $O $S/alpechin_dangiolo2020_table3.tsv $S/dangiolo2020_fig1b_carriers.tsv \
  $W/opt/detect/missed/best_bp/kept.tsv $W/opt/detect/missed/balanced/kept.tsv $W/opt/panels/ctl/ctl.fa.fai strict > $O/pertruth.log 2>&1
cat $O/pertruth.log >&2
log "end"
