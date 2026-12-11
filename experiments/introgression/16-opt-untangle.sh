#!/bin/bash
# impg untangle (-n 0, every target interval) for every panel of 15-opt-panels.sh and every row of untangle_configs.tsv.
# Queries: ctl and y12 every S. cerevisiae haplotype, ais AIS#1 AIS#2, end CIH#1 ABA#0. Targets: every other indexed contig;
# with self=1 the query's own contigs too (self.cov for -s; introgression_call.py skips the query's own rows).
# Usage: 16-opt-untangle.sh [CONFIG_NAME...] (default: every config)
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
P=$W/opt/panels
declare -A QUERIES=([ais]="AIS#1 AIS#2" [end]="CIH#1 ABA#0")
for p in ctl y12; do QUERIES[$p]="$(awk -F'\t' '$2=="Saccharomyces cerevisiae"{printf "%s ", $1}' $P/$p/$p.species.tsv)"; done
log "start: impg $($IMPG --version), queries: ctl ${QUERIES[ctl]}| y12 ${QUERIES[y12]}| ais ${QUERIES[ais]}| end ${QUERIES[end]}"
want=" $* "
tail -n +2 $S/untangle_configs.tsv | while IFS=$'\t' read -r name self args; do
  [ $# -eq 0 ] || [[ "$want" == *" $name "* ]] || continue
  for p in ctl ais end y12; do
    O=$W/opt/untangle/$p/$name/untangle; mkdir -p $O
    idx=$P/$p/$p.impg
    if [[ "$args" == *--unidirectional* ]]; then
      # impg refuses a bidirectional index for a unidirectional run: build a unidirectional index once
      idx=$P/$p/$p.uni.impg
      [ -s $idx ] || $IMPG index -a $P/$p/aln/alignments.paf -i $idx --unidirectional -t $T > $P/$p/index.uni.log 2>&1
    fi
    cut -f1,6 $P/$p/aln/alignments.paf | tr '\t' '\n' | sort -u > $O/../indexed.txt
    for h in ${QUERIES[$p]}; do
      n=${h/\#/-}
      grep "^$h#" $O/../indexed.txt > $O/$n.q.txt
      if [ $self = 1 ]; then cp $O/../indexed.txt $O/$n.r.txt; else grep -v "^$h#" $O/../indexed.txt > $O/$n.r.txt; fi
      /usr/bin/time -v -o $O/$n.time $IMPG untangle -a $P/$p/aln/alignments.paf -i $idx --sequence-files $P/$p/$p.fa -Q $O/$n.q.txt -R $O/$n.r.txt $args -n 0 -t $T > $O/$n.bedpe 2> $O/$n.log
      log "$p $name $h ($args, self $self): $(wc -l < $O/$n.q.txt) query and $(wc -l < $O/$n.r.txt) target contigs, $(grep -vc '^#' $O/$n.bedpe) BEDPE rows, $(grep -E 'Elapsed|Maximum resident' $O/$n.time | tr -s ' \t' ' ' | tr '\n' ' ')"
    done
  done
done
log "end"
