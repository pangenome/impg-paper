#!/usr/bin/env bash
# Sweep of 01-infer.sh over span minimum x anchor ratio, in parallel lanes of 8 cores (each lane runs its settings in turn).
# Usage: 02-sweep.sh IMPG_BINARY "SPANS" "RATIOS" "CORE_RANGES"   (lambda01)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
BIN=$1; SPANS=$2; RATIOS=$3; LANES=($4)
SK=$ROOT/ci-tmp/syncmer-k
mkdir -p "$SK/cand"
combos=(); for s in $SPANS; do for r in $RATIOS; do combos+=("$s:$r"); done; done
log "start sweep: ${#combos[@]} settings on ${#LANES[@]} lanes (${LANES[*]}), impg $BIN"
pids=()
for l in "${!LANES[@]}"; do
  (for i in "${!combos[@]}"; do
     [ $((i % ${#LANES[@]})) = "$l" ] || continue
     IFS=: read -r s r <<< "${combos[$i]}"
     rc=0; taskset -c "${LANES[$l]}" bash "$SK/scripts/cand-01-infer.sh" "$s" "$r" "$BIN" 8 > "$SK/cand/s${s}_r${r}.log" 2>&1 || rc=$?
     echo "$rc" > "$SK/cand/s${s}_r${r}.done"; log "lane $l: span $s ratio $r exit $rc"
   done) &
  pids+=($!)
done
rc=0; for p in "${pids[@]}"; do wait "$p" || rc=1; done
bad=$(awk '$0 != "0"' "$SK"/cand/*.done | wc -l)
log "end sweep: $(ls "$SK"/cand/*.done | wc -l) settings done, $bad with nonzero exit"
[ "$bad" = 0 ] && [ "$rc" = 0 ]
