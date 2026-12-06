#!/bin/bash
# For each S. cerevisiae haplotype (query), run impg untangle against every sequence of the other 10 haplotypes (targets),
# on the FastGA and on the wfmash all-pairs PAF: 1 kb windows, all target intervals reported (-n 0), timed with GNU time -v.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
WIN=1k
QUERIES="S288C#0 ABA#0 AIC#0 CIH#1 AIS#1 AIS#2"
log "start untangle: impg $($IMPG --version) commit $(git -C $IMPG_SRC rev-parse --short HEAD), window $WIN, threads $T, cores '$TS', queries $QUERIES"
for A in fastga wfmash; do
  PAF=$W/input/yeast11.$A.paf
  O=$W/untangle/$A
  mkdir -p $O
  log "$A: PAF $PAF, $(wc -l < $PAF) records"
  # untangle stops on a -Q/-R name that is not in the index: keep only sequences with at least one record
  cut -f1,6 $PAF | tr '\t' '\n' | sort -u > $O/indexed.txt
  log "$A: $(wc -l < $O/indexed.txt) of $(wc -l < $FA.fai) contigs have records; without records: $(cut -f1 $FA.fai | sort | comm -23 - $O/indexed.txt | tr '\n' ' ')"
  rm -f $PAF.impg
  $TS $GTIME -v -o $O/index.time $IMPG index -a $PAF -t $T
  log "$A index: $(grep -E 'Elapsed|Maximum resident' $O/index.time | tr -s ' \t' ' ')"
  for H in $QUERIES; do
    N=${H/\#/-}
    grep "^$H#" $O/indexed.txt > $O/$N.q.txt || true
    grep -v "^$H#" $O/indexed.txt > $O/$N.r.txt
    log "$A $H: $(wc -l < $O/$N.q.txt) query contigs ($(grep -c "^$H#" $FA.fai) in the FASTA), $(wc -l < $O/$N.r.txt) target contigs"
    [ -s $O/$N.q.txt ]
    $TS $GTIME -v -o $O/$N.time $IMPG untangle -a $PAF -Q $O/$N.q.txt -R $O/$N.r.txt -w $WIN -n 0 -t $T > $O/$N.bedpe 2> $O/$N.log
    cat $O/$N.log
    log "$A $H: $(grep -vc '^#' $O/$N.bedpe) BEDPE rows, $(grep -E 'Elapsed|Maximum resident' $O/$N.time | tr -s ' \t' ' ')"
  done
done
log "end untangle"
