#!/usr/bin/env bash
# impg lace --deterministic on the 514 giant:0.99 partition GFAs: md5 across runs and thread counts.
# Usage: lacerep.sh TREE "THREADS..." REPS
set -euxo pipefail
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235
S=$Y/ci-tmp/partfix; T=$1; L=$S/lacerep/$T; mkdir -p $L
IMPG=$S/target-$T/release/impg
LIST=$Y/analysis/yeast12/graph/wfmash.giant_0.99.paf/gfa.list
echo "$(date -Is) impg $IMPG, $(wc -l < $LIST) GFAs"
for t in $2; do for r in $(seq 1 $3); do
  o=$L/t$t.r$r
  /usr/bin/time -f '%e %M' -o $o.time taskset -c 0-31 $IMPG lace -l $LIST -o $o.gfa --compress none --sequence-files $Y/input/yeast12.fa --fill-gaps 2 --deterministic -t $t > $o.log 2>&1
  echo "RUN $T t$t r$r $(md5sum < $o.gfa | cut -c1-32) wall_s,maxrss_kib $(cat $o.time)"
done; done
o=$(ls $L/*.gfa | head -1)
python3 -I $Y/scripts/gfa_check.py $o $Y/input/yeast12.fa > $L/check.tsv 2> $L/check.log
echo "CHECK $T $(tail -1 $L/check.tsv | cut -f2-)"
touch $L/done
