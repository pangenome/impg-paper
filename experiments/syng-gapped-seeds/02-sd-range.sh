#!/usr/bin/env bash
# Tuning on the 8 human SD tiles only: --syng-seed-max-skip 1 with a looser per-seed range limit (--syng-seed-skip-max-range 10000 and 1000000;
# 01-runs.sh used the default 1000, which skipped 133 ranges in 5 of the 8 SD tiles). The window file keeps every row but marks non-SD tiles as
# "skip", so tile indices match the truth run h_paf. -> $W/tables/sd-range.tsv
set -euxo pipefail
source "$(dirname "$0")/config.sh"
log "start 02-sd-range"
SW=$W/data/human-windows.sd.tsv; mkdir -p $W/data
awk -F'\t' 'BEGIN{OFS="\t"} $5=="tile" && $6!="sd"{$5="skip"} {print}' $D/human-windows.tsv > $SW
log "SD tiles: $(awk -F'\t' '$5=="tile"' $SW | wc -l)"
export SYNG_EMIT_PROFILE=1 CONCURRENT="yes: r10000 and r1000000 on separate core ranges"
HF=$D/human5.fa; HX=$SO/idx/human5/human5.syng
declare -A PIDS
for r in 10000 1000000; do
  n=h_sd_skip1_r$r; c=$([ $r = 10000 ] && echo 64-71 || echo 72-79)
  [ -e $W/out/$n.done ] || { WIN=$SW P=8 CORES=$c bash $S/query.sh $n $IMPG_SKIP $HF -a $HX --syng-max-chain-gap $GAP --syng-seed-max-skip 1 --syng-seed-skip-max-range $r > $W/logs/$n.log 2>&1 & PIDS[$n]=$!; }
done
for n in "${!PIDS[@]}"; do wait ${PIDS[$n]} || { log "ERROR $n failed, see $W/logs/$n.log"; exit 1; }; log "end $n"; done
for n in h_sd_skip1_r10000 h_sd_skip1_r1000000; do
  log "$n: skip_matches $(cat $W/out/$n/*.err | grep -o 'skip_matches=[0-9]*' | cut -d= -f2 | paste -sd+ | bc), skip_ranges_capped $(cat $W/out/$n/*.err | grep -o 'skip_ranges_capped=[0-9]*' | cut -d= -f2 | paste -sd+ | bc)"
done
python3 $S/score.py $SW $HF.fai $S/human5.groups h_paf $W/tables/sd-range.tsv $W/out h_main h_skip1 h_sd_skip1_r10000 h_sd_skip1_r1000000 h_paf
log "end 02-sd-range"
