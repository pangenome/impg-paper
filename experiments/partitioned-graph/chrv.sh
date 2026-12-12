#!/usr/bin/env bash
# Quick check on yeast12 chrV: impg query -o gfa --gfa-engine pggb on ABA#0#chrV with --deterministic at 1, 8, 32 threads.
# Usage: chrv.sh TREE   (binary in target-TREE). Prints md5, wall and RSS per thread count.
set -euxo pipefail
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235; S=$Y/ci-tmp/partfix; T=$1; IMPG=$S/target-$T/release/impg
read -r _ file idx < <(awk -F'\t' '$1 == "wfmash.none.paf"' $Y/analysis/yeast12/graph/inputs.tsv)
O=$S/chrv/$T; rm -rf $O; mkdir -p $O; cd $O
for t in 1 8 32; do
  /usr/bin/time -f '%e %M' -o t$t.time taskset -c 0-31 $IMPG query -a "$file" -i "$idx" --sequence-files $Y/input/yeast12.fa -r 'ABA#0#chrV:0-576826' -d 0 \
    -o gfa --gfa-engine pggb --deterministic -t $t > t$t.gfa 2> t$t.log
  echo "CHRV $T t$t wall_s,rss_kib $(cat t$t.time) md5 $(md5sum < t$t.gfa | cut -c1-12) paths $(grep -c '^P' t$t.gfa)"
done
