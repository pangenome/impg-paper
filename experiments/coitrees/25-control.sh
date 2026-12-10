#!/usr/bin/env bash
# Control for build-to-build noise: a second build of impg main (main2, same source) next to main, fix and
# hybridtip. REPS rounds, build order rotated each round: `impg index` on yeast50 (fresh file each time) and q5
# (transitive windows) on one shared index, so every build answers the same query from the same bytes.
# Output: bench-impg/control.tsv
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees
reps=$1
rm -f "$W/logs/25-control.done"
[ -x "$W/impg-main2/target/release/impg" ] || CARGO_BUILD_JOBS=32 bash "$W/scripts/06-build-impg.sh" main2 crates > "$W/logs/06-build-impg.main2.log" 2>&1
for b in main main2 fix hybridtip; do echo "$b $(md5sum < "$W/impg-$b/target/release/impg" | cut -c1-32)"; done
paf=$W/align/yeast50/aln/alignments.paf; B=$W/bench-impg/yeast50-hybridtip; idx=$B/main.rep1.impg
o=$W/bench-impg/control; mkdir -p "$o"; f=$W/bench-impg/control.tsv
echo -e "build\trep\tstep\twall_s\tuser_s\tsys_s\tmaxrss_kib\tmd5" > "$f"
builds=(main main2 fix hybridtip)
for r in $(seq 1 "$reps"); do
  rot=$(( (r - 1) % 4 )); order=("${builds[@]:$rot}" "${builds[@]:0:$rot}")
  for b in "${order[@]}"; do
    /usr/bin/time -f '%e\t%U\t%S\t%M' -o "$o/t" "$W/impg-$b/target/release/impg" index -a "$paf" -i "$o/$b.impg" -t 16 -v 0 > /dev/null 2> "$o/err"
    echo -e "$b\t$r\tindex\t$(cat "$o/t")\t$(md5sum < "$o/$b.impg" | cut -c1-32)" | tee -a "$f"
    rm -f "$o/$b.impg"
    /usr/bin/time -f '%e\t%U\t%S\t%M' -o "$o/t" "$W/impg-$b/target/release/impg" query -a "$paf" -i "$idx" -t 16 -b "$B/windows.bed" -x -m 2 --no-merge -o bed > "$o/out" 2> "$o/err"
    echo -e "$b\t$r\tq5\t$(cat "$o/t")\t$(md5sum < "$o/out" | cut -c1-32)" | tee -a "$f"
  done
done
echo "[$(date -Is)] end 25-control"
touch "$W/logs/25-control.done"
