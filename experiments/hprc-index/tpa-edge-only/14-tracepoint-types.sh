#!/usr/bin/env bash
# octopus10: yeast12, every TPA tracepoint type and metric (EB, DB, FL): border-only (impg 3004c0d) against full CIGAR (impg-tpaoff 33fca0d) and against the PAF.
# 128 tiles of 100 kb and 1,280 windows of 777 bp, one hop and transitive (-x), --no-merge.
set -euo pipefail
W=/scratch/guarracino/tmp/impg-paper/tpaedge-y12/tptypes; mkdir -p $W/o $W/tmp; cd $W; export TMPDIR=$W/tmp
N=/moosefs/guarracino/tools/impg-tpapin/impg F=/moosefs/guarracino/tools/impg-tpaoff/impg
cp /moosefs/guarracino/tmp/impg-paper/tptypes/*.tpa* .; ln -sf ../in/y12.paf paf.paf; ln -sf ../in/yeast12.fa* .
cp ../in/y12.tiles.bed a.bed; awk -v OFS='\t' '{for (i = 0; i < 10; i++) {s = $2 + 137 + i * 9973; if (s + 777 <= $3) print $1, s, s + 777}}' ../in/y12.tiles.bed > b.bed; wc -l a.bed b.bed
q() { local t=$1 b=$2 m=$3 v=$4 f=$1.tpa x=$N; [ $t = paf ] && f=paf.paf; [ $v = full ] && x=$F
  local TIMEFORMAT=%U; { time $x query -a $f -i $t.$v.impg --sequence-files yeast12.fa -b $b.bed --no-merge $([ $m = x ] && echo -x) -o bed -t 4 -v 0 2> o/$t.$b.m$m.$v.err > o/$t.$b.m$m.$v.raw; } 2> o/$t.$b.m$m.$v.time; sort o/$t.$b.m$m.$v.raw > o/$t.$b.m$m.$v; }
export -f q; export N F
T="eb db eb-variable db-variable eb-mixed db-mixed fl fl-nodiff"
for t in $T; do for v in full border; do echo "$t a 1 $v"; done; done | xargs -P 10 -L1 bash -euo pipefail -c 'q $0 $1 $2 $3'; q paf a 1 border
{ for t in $T; do for v in full border; do echo "$t b 1 $v"; echo "$t b x $v"; echo "$t a x $v"; done; done; echo paf b 1 border; echo paf b x border; echo paf a x border; } | xargs -P 10 -L1 bash -euo pipefail -c 'q $0 $1 $2 $3'
echo "type bed hops rows_full rows_border differ_full_border rows_paf equal_to_paf user_full user_border"
for t in $T; do for b in a b; do for m in 1 x; do p=o/$t.$b.m$m; echo $t $b $m $(wc -l < $p.full) $(wc -l < $p.border) $(comm -3 $p.full $p.border | wc -l) $(wc -l < o/paf.$b.m$m.border) $(comm -12 $p.border o/paf.$b.m$m.border | wc -l) $(cat $p.full.time $p.border.time); done; done; done
cat o/*.err | head -5
