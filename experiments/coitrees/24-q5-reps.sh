#!/usr/bin/env bash
# Extra paired reps of the slowest query (q5, transitive windows, yeast50), main vs hybridtip, each build on its
# own rep-1 index from bench-impg/yeast50-hybridtip. Runs after 23-order-clean. Output: bench-impg/q5-extra.tsv
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees
reps=$1
B=$W/bench-impg/yeast50-hybridtip; paf=$W/align/yeast50/aln/alignments.paf
rm -f "$W/logs/24-q5-reps.done"
t=0; until [ -f "$W/logs/23-order-clean.done" ]; do sleep 30; t=$((t + 30)); [ "$t" -lt 14400 ] || { echo "timeout waiting for 23"; exit 1; }; done
f=$W/bench-impg/q5-extra.tsv; echo -e "build\trep\twall_s\tuser_s\tsys_s\tmaxrss_kib\tmd5" > "$f"
for r in $(seq 1 "$reps"); do
  order=(main hybridtip); (( r % 2 == 0 )) && order=(hybridtip main)
  for b in "${order[@]}"; do
    /usr/bin/time -f '%e\t%U\t%S\t%M' -o "$W/bench-impg/q5.time" "$W/impg-$b/target/release/impg" query -a "$paf" -i "$B/$b.rep1.impg" -t 16 -b "$B/windows.bed" -x -m 2 --no-merge -o bed > "$W/bench-impg/q5.out" 2> "$W/bench-impg/q5.err"
    echo -e "$b\t$r\t$(cat "$W/bench-impg/q5.time")\t$(md5sum < "$W/bench-impg/q5.out" | cut -c1-32)" | tee -a "$f"
  done
done
echo "[$(date -Is)] end 24-q5-reps"
touch "$W/logs/24-q5-reps.done"
