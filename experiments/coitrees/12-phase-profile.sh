#!/usr/bin/env bash
# Per-phase time and memory of tree construction for one coitrees commit: copy it (03-make-variant.sh),
# add timers (03c-instrument.py), build the harness, and run REPS constructions per (meta, n).
# Usage: 12-phase-profile.sh NAME COMMIT REPS "N..." "META..."
# Output: $W/phase/NAME.tsv  (name meta n rep phase seconds VmRSS_kib VmHWM_kib), done file NAME.done
set -euxo pipefail
W=${W:-/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees}
name=$1; commit=$2; reps=$3; ns=($4); metas=($5)
mkdir -p "$W/phase"; f=$W/phase/$name.tsv; rm -f "$W/phase/$name.done"
if [ ! -d "$W/h-p$name" ]; then
  bash "$W/scripts/03-make-variant.sh" "p$name" "$commit"
  python3 "$W/scripts/03c-instrument.py" "$W/h-p$name/src/nosimd.rs"
fi
bash "$W/scripts/04-build-harness.sh" "p$name" prof ""
H=$W/hb-prof-p$name/target/release/coitrees-harness
echo -e "name\tmeta\tn\trep\tphase\tseconds\tvmrss_kib\tvmhwm_kib" > "$f"
for n in "${ns[@]}"; do for m in "${metas[@]}"; do for r in $(seq 1 "$reps"); do
  echo "[$(date -Is)] $name $m n=$n rep=$r"
  "$H" bench new basic "$m" "$n" $((1000 + r)) 1000 2> "$W/phase/$name.last.err" > "$W/phase/$name.last.out"
  awk -v OFS='\t' -v a="$name" -v m="$m" -v n="$n" -v r="$r" '$1 == "[veb-phase]" {print a, m, n, r, $2, $3, $4, $5}' "$W/phase/$name.last.err" | tee -a "$f"
  cat "$W/phase/$name.last.out"
done; done; done
echo "[$(date -Is)] end phase profile $name"
touch "$W/phase/$name.done"
