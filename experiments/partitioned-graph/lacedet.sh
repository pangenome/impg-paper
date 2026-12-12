#!/usr/bin/env bash
# Is impg lace deterministic? Lace the same 514 giant_0.99 partition GFAs (byte-identical before/after) twice with d98a430.
set -euxo pipefail
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235
S=$Y/ci-tmp/partfix; L=$S/lacedet; mkdir -p $L
for r in 1 2; do
  taskset -c 0-31 $Y/impg-d98a430/target/release/impg lace -l $Y/analysis/yeast12/graph/wfmash.giant_0.99.paf/gfa.list -o $L/run$r.gfa --compress none --sequence-files $Y/input/yeast12.fa --fill-gaps 2 --deterministic -t 32 > $L/run$r.log 2>&1
done
md5sum $L/run1.gfa $L/run2.gfa $Y/analysis/yeast12/graph/wfmash.giant_0.99.paf/laced.gfa
touch $L/done
