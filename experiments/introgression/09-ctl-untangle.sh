#!/bin/bash
# FastGA all-pairs alignment of the control set (impg align, as experiments/yeast235/02-align.sh), index, then impg untangle
# per S. cerevisiae haplotype, 1 kb windows, -n 0, in two target sets:
#   all:   every other haplotype (what the full run does)
#   noalp: every other haplotype except the other 3 Alpechin strains (for an Alpechin query; for the others same as all),
#          because Alpechin strains share introgressions and a shared S. paradoxus segment can make another Alpechin strain the best target.
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
FA=$W/input/ctl.fa
A=$W/align
mkdir -p $A
log "start: impg $($IMPG --version), FASTA $FA, threads $T"
/usr/bin/time -v -o $A/align.time $IMPG align --sequence-files $FA --format paf --aligner fastga --sparsify none -o $A/aln --temp-dir $TMPDIR -t $T -v 2 > $A/align.log 2>&1
grep -E 'Elapsed|Maximum resident|Exit status' $A/align.time >&2
PAF=$A/aln/alignments.paf
log "PAF $PAF: $(wc -l < $PAF) records, $(stat -c%s $PAF) bytes"
/usr/bin/time -v -o $A/index.time $IMPG index -a $PAF -i $A/ctl.impg -t $T > $A/index.log 2>&1
grep -E 'Elapsed|Maximum resident|Exit status' $A/index.time >&2
cut -f1,6 $PAF | tr '\t' '\n' | sort -u > $A/indexed.txt
log "contigs with records: $(wc -l < $A/indexed.txt) of $(wc -l < $FA.fai); without: $(cut -f1 $FA.fai | sort | comm -23 - $A/indexed.txt | tr '\n' ' ')"
for mode in all noalp; do
  O=$W/untangle/$mode/untangle
  mkdir -p $O
  awk -F'\t' '$2=="Saccharomyces cerevisiae"{print $1}' $W/input/ctl.species.tsv | while read -r h; do
    n=${h/\#/-}
    grep "^$h#" $A/indexed.txt > $O/$n.q.txt
    excl="^$h#"
    if [ $mode = noalp ] && [[ " $ALPECHIN " == *" $h "* ]]; then for a in $ALPECHIN; do excl="$excl|^$a#"; done; fi
    grep -v -E "$excl" $A/indexed.txt > $O/$n.r.txt
    log "$mode $h: $(wc -l < $O/$n.q.txt) query contigs ($(grep -c "^$h#" $FA.fai) in FASTA), $(wc -l < $O/$n.r.txt) target contigs, excluded pattern '$excl'"
    [ -s $O/$n.q.txt ]
    /usr/bin/time -v -o $O/$n.time $IMPG untangle -a $PAF -i $A/ctl.impg --sequence-files $FA -Q $O/$n.q.txt -R $O/$n.r.txt -w 1k -n 0 -t $T > $O/$n.bedpe 2> $O/$n.log
    log "$mode $h: $(grep -vc '^#' $O/$n.bedpe) BEDPE rows, $(grep -E 'Elapsed|Maximum resident' $O/$n.time | tr -s ' \t' ' ' | tr '\n' ' ')"
  done
done
log "end"
