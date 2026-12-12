#!/bin/bash
# Filter comparison on the main panels (request of the sweepga chain-filter agent, 2026-12-12): the unfiltered FastGA -H -f2 PAF of the impg
# align default (impg 6546e0a --no-filter), filtered by sweepga 59ecb30 --num-mappings 1:1 (today), sweepga target-fix --num-mappings 1:1
# (chain11, 1:1 on chains) and sweepga 59ecb30 --num-mappings many:many (mm). "today" must equal the default PAF (opt/detect/def) in the
# first 12 columns, else the script stops. Then impg index and untangle -w 100 -n 0 (impg d98a430) of the queries, in the layout of
# 25-detect-align.sh (ctl) and 55-ais-align.sh (ais) so that 62-ladder.sh scores them.
# Usage: 67-filters.sh PANEL(ctl|ais)
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
panel=$1
H=$ROOT/ci-tmp/hapseeds/chain11
SW_TODAY=$H/sweepga/target/release/sweepga; SW_CHAIN=$H/target-fix/release/sweepga
P=$W/opt/panels/$panel; R=$W/opt/detect/raw/$panel; mkdir -p $R
if [ $panel = ctl ]; then Q="AHL#0 AIE#0 AVB#0 CPG_1a#0"; DEF=$W/opt/detect/def/aln/alignments.paf; else Q="AIS#1 AIS#2"; DEF=$W/opt/detect/def/ais/aln/alignments.paf; fi
log "start: panel $panel, queries $Q"
/usr/bin/time -v -o $R/align.time $ROOT/impg-6546e0a/target/release/impg align --sequence-files $P/$panel.fa --format paf --no-filter --sparsify none \
  -o $R/aln --temp-dir $TMPDIR -t $T -v 2 > $R/align.log 2>&1
RAW=$R/aln/alignments.paf
log "raw PAF: $(wc -l < $RAW) records"
$SW_TODAY $RAW --num-mappings 1:1 -t $T > $R/today.paf 2> $R/today.log
$SW_CHAIN $RAW --num-mappings 1:1 -t $T > $R/chain11.paf 2> $R/chain11.log
$SW_TODAY $RAW --num-mappings many:many -t $T > $R/mm.paf 2> $R/mm.log
for f in today chain11 mm; do log "$f: $(wc -l < $R/$f.paf) records"; done
a=$(cut -f1-12 $R/today.paf | sort | md5sum | cut -c1-32); b=$(cut -f1-12 $DEF | sort | md5sum | cut -c1-32)
log "today first 12 columns md5 $a, default PAF $b ($(wc -l < $DEF) records)"
[ "$a" = "$b" ]
for v in chain11 mm; do
  if [ $panel = ctl ]; then D=$W/opt/detect/$v; O=$D/untangle/ctl/w100/untangle; else D=$W/opt/detect/$v/ais; O=$D/untangle/w100/untangle; fi
  mkdir -p $O $D/aln; cp $R/$v.paf $D/aln/alignments.paf
  $IMPG index -a $D/aln/alignments.paf -i $D/$panel.impg -t $T > $D/index.log 2>&1
  cut -f1,6 $D/aln/alignments.paf | tr '\t' '\n' | sort -u > $D/indexed.txt
  for h in $Q; do
    n=${h/\#/-}
    grep "^$h#" $D/indexed.txt > $O/$n.q.txt
    grep -v "^$h#" $D/indexed.txt > $O/$n.r.txt
    $IMPG untangle -a $D/aln/alignments.paf -i $D/$panel.impg --sequence-files $P/$panel.fa -Q $O/$n.q.txt -R $O/$n.r.txt -w 100 -n 0 -t $T > $O/$n.bedpe 2> $O/$n.log
    log "$v $h: $(wc -l < $O/$n.r.txt) targets, $(grep -vc '^#' $O/$n.bedpe) BEDPE rows"
  done
  [ $panel = ais ] && echo 0 > $D/55.done
done
log "end"
