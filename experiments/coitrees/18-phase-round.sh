#!/usr/bin/env bash
# Phase profile of every variant in one interleaved round (rep outermost, variant order rotated each rep), so
# all variants see the same machine load. Uses the instrumented harnesses built by 12-phase-profile.sh.
# Usage: 18-phase-round.sh REPS "N..." "META..." VARIANT...   Output: $W/phase/round.tsv, phase/round.done
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees
reps=$1; ns=($2); metas=($3); shift 3; vs=("$@")
f=$W/phase/round.tsv; rm -f "$W/phase/round.done"
echo -e "name\tmeta\tn\trep\tphase\tseconds\tvmrss_kib\tvmhwm_kib" > "$f"
echo "[$(date -Is)] round reps=$reps n=${ns[*]} meta=${metas[*]} variants=${vs[*]} load: $(cut -d' ' -f1-3 /proc/loadavg)"
for r in $(seq 1 "$reps"); do
  k=${#vs[@]}; rot=$(( (r - 1) % k ))
  order=("${vs[@]:$rot}" "${vs[@]:0:$rot}")
  for n in "${ns[@]}"; do for m in "${metas[@]}"; do for v in "${order[@]}"; do
    H=$W/hb-prof-p$v/target/release/coitrees-harness
    "$H" bench new basic "$m" "$n" $((1000 + r)) 1000 2> "$W/phase/round.last.err" > "$W/phase/round.last.out"
    awk -v OFS='\t' -v a="$v" -v m="$m" -v n="$n" -v r="$r" '$1 == "[veb-phase]" {print a, m, n, r, $2, $3, $4, $5}' "$W/phase/round.last.err" >> "$f"
    echo "[$(date -Is)] rep $r $v $m n=$n: $(cut -f4,7 "$W/phase/round.last.out") (build_s, peak_added_kib) load $(cut -d' ' -f1 /proc/loadavg)"
  done; done; done
done
echo "[$(date -Is)] end round"
touch "$W/phase/round.done"
