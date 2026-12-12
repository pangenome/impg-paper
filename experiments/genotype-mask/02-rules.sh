#!/usr/bin/env bash
# Run 01-infer.sh for every masking rule, spread over lanes of cores (each lane runs its rules in turn), done-file per rule.
# Usage: 02-rules.sh IMPG_BINARY "NAME=RULE ..." "CORE_RANGES"   (lambda01)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
BIN=$1; RULES=($2); LANES=($3)
M=$ROOT/ci-tmp/genotype-mask
log "start rules: ${#RULES[@]} rules on ${#LANES[@]} lanes (${LANES[*]}), impg $BIN"
pids=()
for l in "${!LANES[@]}"; do
  (for i in "${!RULES[@]}"; do
     [ $((i % ${#LANES[@]})) = "$l" ] || continue
     n=${RULES[$i]%%=*}; r=${RULES[$i]#*=}
     rc=0; taskset -c "${LANES[$l]}" bash "$M/scripts/01-infer.sh" "$n" "$BIN" "$r" 8 > "$M/runs/$n.log" 2>&1 || rc=$?
     echo "$rc" > "$M/runs/$n.done"; log "lane $l: $n ($r) exit $rc"
   done) &
  pids+=($!)
done
rc=0; for p in "${pids[@]}"; do wait "$p" || rc=1; done
log "end rules: exits $(for x in "${RULES[@]}"; do printf '%s=%s ' "${x%%=*}" "$(cat "$M/runs/${x%%=*}.done")"; done)"
bad=$(for x in "${RULES[@]}"; do cat "$M/runs/${x%%=*}.done"; done | awk '$0 != "0"' | wc -l)
[ "$rc" = 0 ] && [ "$bad" = 0 ]
