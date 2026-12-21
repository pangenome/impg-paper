#!/usr/bin/env bash
# Alternative truth aligners: minimap2 -x asm5 -c and wfmash (defaults: -p 90 -s 5k, 1 mapping per segment), S288C#0
# chromosomes (query) onto each of the 47 other haplotypes (target), as the experiment's 01-build.sh does with asm20.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
log "start align: minimap2 $($MM2 --version), wfmash $($WFMASH --version 2>&1 | head -1), cores $CORES"
for f in $W/hap/*.fa; do b=$(basename $f); [ $b = r64.fa ] && continue; ln -sf $f $R/hap/$b; [ -s $R/hap/$b.fai ] || samtools faidx $R/hap/$b; done
ls $R/hap/*.fa | xargs -n1 basename | sed 's/\.fa$//' | grep -vx 'S288C#0' > $R/hap/haplotypes.txt
[ "$(wc -l < $R/hap/haplotypes.txt)" = 47 ]
Q=$R/hap/S288C#0.fa
taskset -c $CORES xargs -P 8 -I{} sh -c "[ -s $R/aln/asm5/{}.paf ] || { $MM2 -x asm5 -c -t 4 $R/hap/{}.fa $Q > $R/aln/asm5/{}.tmp 2> $R/aln/asm5/{}.log && mv $R/aln/asm5/{}.tmp $R/aln/asm5/{}.paf; }" < $R/hap/haplotypes.txt
log "asm5 done: $(cat $R/aln/asm5/*.paf | wc -l) records"
taskset -c $CORES xargs -P 6 -I{} sh -c "[ -s $R/aln/wfmash/{}.paf ] || { $WFMASH -t 8 $R/hap/{}.fa $Q > $R/aln/wfmash/{}.tmp 2> $R/aln/wfmash/{}.log && mv $R/aln/wfmash/{}.tmp $R/aln/wfmash/{}.paf; }" < $R/hap/haplotypes.txt
log "wfmash done: $(cat $R/aln/wfmash/*.paf | wc -l) records"
for a in asm5 wfmash; do for h in $(cat $R/hap/haplotypes.txt); do
  log "$a $h: $(wc -l < $R/aln/$a/$h.paf) records, $(awk '{s += $4 - $3} END {print s + 0}' $R/aln/$a/$h.paf) S288C bp in all records"; done; done
log "end align"
