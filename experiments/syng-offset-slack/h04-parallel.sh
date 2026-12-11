#!/usr/bin/env bash
# Finish the human runs sooner (2026-12-10). Each N run is serial-bound on 4 satellite tiles (about 2,600 s each at -t 1), so after h_N1 (started by h03-runs.sh,
# whose driver we stopped) we run h_N2, h_N4, h_N8, h_paf and h_tpa at the same time, each on its own 32-core range, and the human syncmer dump in parallel.
# Then h03-runs.sh again: it skips every run with a .done file and writes identity, tables, diag, steps and gapped.
# Usage: h04-parallel.sh H_N1_QUERY_PID   -> $W/h04-parallel.done
set -euxo pipefail
export WIN=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/syng-offset-slack/data/human-windows.tsv
source "$(dirname "$0")/config.sh"
N1PID=$1; FA=$D/human5.fa; X=$W/idx/human5/human5.syng
log "start h04-parallel: h_N1 query.sh pid $N1PID"
mkdir -p $W/dump
if [ ! -s $W/dump/human5.tsv ]; then
  log "start human syncmer dump on core 224"
  ( taskset -c 224 $W/syncmers 8 63 7 < $FA > $W/dump/human5.tsv.tmp && mv $W/dump/human5.tsv.tmp $W/dump/human5.tsv ) & DUMP=$!
else DUMP=""; fi
while [ ! -e $W/out/h_N1.done ]; do
  kill -0 $N1PID 2>/dev/null || { [ -e $W/out/h_N1.done ] && break; log "ERROR: h_N1 query.sh (pid $N1PID) exited without $W/out/h_N1.done"; exit 1; }
  sleep 20
done
log "h_N1 done; starting h_N2 h_N4 h_N8 h_paf h_tpa concurrently"
export CONCURRENT="yes: h_N2 h_N4 h_N8 h_paf h_tpa on separate 32-core ranges"
declare -A PIDS
run() { local name=$1 cores=$2; shift 2; [ -e $W/out/$name.done ] && { log "skip $name: done"; return; }
  CORES=$cores bash $S/query.sh $name "$@" > $W/logs/$name.log 2>&1 & PIDS[$name]=$!; log "launched $name on cores $cores, pid ${PIDS[$name]}"; }
run h_N2 64-95 $IMPG_FEAT $FA -a $X --syng-max-chain-gap $GAP --syng-seed-offset-slack 2
run h_N4 96-127 $IMPG_FEAT $FA -a $X --syng-max-chain-gap $GAP --syng-seed-offset-slack 4
run h_N8 128-159 $IMPG_FEAT $FA -a $X --syng-max-chain-gap $GAP --syng-seed-offset-slack 8
run h_paf 160-191 $IMPG_MAIN $FA -a $W/align/human5/paf/aln/alignments.paf -i $W/idx/human5/paf.impg
run h_tpa 192-223 $IMPG_MAIN $FA -a $W/align/human5/tpa/aln/alignments.tpa -i $W/idx/human5/tpa.impg
nfail=0
for n in "${!PIDS[@]}"; do if wait ${PIDS[$n]}; then log "end $n: ok"; else log "ERROR $n failed, see $W/logs/$n.log"; nfail=$((nfail+1)); fi; done
if [ -n "$DUMP" ]; then wait $DUMP || { log "ERROR human syncmer dump failed"; exit 1; }; log "end human syncmer dump: $(wc -l < $W/dump/human5.tsv) syncmers"; fi
[ $nfail -eq 0 ] || { log "ERROR $nfail concurrent runs failed"; exit 1; }
log "start h03-runs.sh (skips finished runs)"
bash $S/h03-runs.sh > $W/logs/h03-runs.2.log 2>&1
touch $W/h03-runs.done
log "end h04-parallel"
