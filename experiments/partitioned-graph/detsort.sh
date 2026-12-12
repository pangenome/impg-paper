#!/usr/bin/env bash
# Deterministic batched SGD (gfasort src-det2) vs Hogwild on the wfmash.none laced yeast12 graph.
# det32 and hog32 run alone on cores 0-31 for timing, then det8 (cores 0-7) and det1 (core 31) together for the md5 check.
set -euxo pipefail
S=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/partfix; P=$S/sortprof; G=$S/after/wfmash.none.paf/laced.gfa
cd $P; rm -f detsort.tsv detsort.done
until [ -e $S/logs/strand-yeast.done ]; do sleep 30; done
run() { /usr/bin/time -f '%e %M' -o $1.time taskset -c $2 target/release/sortprof $G $3 $4 $1.gfa > $1.log 2>&1; }
row() { echo "$1 $(cat $1.time) sgd_s $(grep -o 'Y sgd threads [0-9]* [0-9.]*' $1.log | awk '{print $5}') $(md5sum < $1.gfa | cut -c1-12) $(python3 -I $S/linklen.py $1.gfa | cut -f4-)" | tee -a detsort.tsv; }
echo "$(date -Is) detsort start"
run det32 0-31 32 det; row det32
run hog32 0-31 32 hogwild; row hog32
run det8 0-7 8 det & a=$!
run det1 31 1 det & b=$!
wait $a; wait $b; row det8; row det1
echo "$(date -Is) detsort end"; touch detsort.done
