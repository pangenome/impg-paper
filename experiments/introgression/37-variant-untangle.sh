#!/bin/bash
# impg untangle (-n 0) of the four Alpechin queries on an existing alignment variant of 25-detect-align.sh (index and PAF there),
# for the untangle configurations given.
# Usage: 37-variant-untangle.sh VARIANT UNTANGLE_CONFIG...
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
v=$1; shift
D=$W/opt/detect/$v
P=$W/opt/panels/ctl
PAF=$D/aln/alignments.paf
[ -s $D/ctl.impg ]
log "start: variant $v, untangle configurations $*"
for u in "$@"; do
  a=$(awk -F'\t' -v u=$u '$1==u{print $3}' $S/untangle_configs.tsv)
  [ -n "$a" ]
  O=$D/untangle/ctl/$u/untangle; mkdir -p $O
  for h in AHL#0 AIE#0 AVB#0 CPG_1a#0; do
    n=${h/\#/-}
    grep "^$h#" $D/indexed.txt > $O/$n.q.txt
    grep -v "^$h#" $D/indexed.txt > $O/$n.r.txt
    /usr/bin/time -v -o $O/$n.time $IMPG untangle -a $PAF -i $D/ctl.impg --sequence-files $P/ctl.fa -Q $O/$n.q.txt -R $O/$n.r.txt $a -n 0 -t $T > $O/$n.bedpe 2> $O/$n.log
    log "$v $u $h: $(grep -vc '^#' $O/$n.bedpe) BEDPE rows"
  done
done
log "end"
