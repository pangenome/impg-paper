#!/usr/bin/env bash
# Paired coitrees-only benchmark: one tree construction + NQ queries per process, base vs candidate,
# REPS reps with the order reversed every other rep, for each N and metadata type.
# Usage: 08-coitrees-bench.sh HARNESS_DIR LABEL TREE REPS NQ "N..." "META..."
#   TREE = basic | simd ; META = unit (no metadata, 20-byte node) | qm (impg QueryMetadata layout, 64-byte node)
# Output: $W/bench-coitrees/LABEL.tsv, done file LABEL.done
set -euxo pipefail
W=${W:-/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees}
H=$1/target/release/coitrees-harness; label=$2; tree=$3; reps=$4; nq=$5; ns=($6); metas=($7)
out=$W/bench-coitrees; mkdir -p "$out"; f=$out/$label.tsv
rm -f "$out/$label.done"
echo -e "impl\ttree\tmeta\tn\tinterval_bytes\tbuild_s\trss_before_kib\thwm_kib\tbuild_peak_added_kib\tquery_s\tchecksum\tmeta_bytes\trep\tprocess_maxrss_kib\tprocess_wall\tseed" > "$f"
echo "[$(date -Is)] $label harness=$H ($(md5sum < "$H" | cut -c1-32)) $("$H" which) tree=$tree reps=$reps nq=$nq n=${ns[*]} meta=${metas[*]} host=$(hostname)"
for n in "${ns[@]}"; do for m in "${metas[@]}"; do for r in $(seq 1 "$reps"); do
  order=(base new); (( r % 2 == 0 )) && order=(new base)
  for imp in "${order[@]}"; do
    seed=$((1000 + r))
    row=$(/usr/bin/time -f '%M\t%e' -o "$out/$label.last.time" "$H" bench "$imp" "$tree" "$m" "$n" "$seed" "$nq")
    echo -e "$row\t$r\t$(cat "$out/$label.last.time")\t$seed" | tee -a "$f"
  done
done; done; done
echo "[$(date -Is)] end $label"
touch "$out/$label.done"
