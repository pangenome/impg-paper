#!/usr/bin/env bash
# Layout quality of deterministic batched SGD by batch size (one update per DIV nodes), wfmash.none laced graph, 32 threads.
set -euxo pipefail
S=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/partfix; P=$S/sortprof-exp2; G=$S/after/wfmash.none.paf/laced.gfa
cd $P
for d in "$@"; do
  GFASORT_BATCH_DIV=$d /usr/bin/time -f '%e %M' -o div$d.time taskset -c 0-31 target/release/sortprof $G 32 det div$d.gfa > div$d.log 2>&1
  echo "div$d $(cat div$d.time) sgd_s $(grep -o 'Y sgd threads 32 [0-9.]*' div$d.log | awk '{print $5}') $(md5sum < div$d.gfa | cut -c1-12) $(python3 -I $S/linklen.py div$d.gfa | cut -f4-)" | tee -a divs.tsv
done
touch divs.done
