#!/usr/bin/env bash
# SYNG with --syng-seed-max-skip on the 40 human tiles (tuned case: 8 SD tiles; holdouts: unique, VNTR, alpha, HSat) and on yeast11-cer (holdout).
# Runs: main a37c3ee, skip branch at max-skip 0 (must be byte-identical to main) and at max-skip 1, all with --syng-max-chain-gap 30000 and
# SYNG_EMIT_PROFILE=1 (skip_matches / skip_ranges_capped counters on stderr). The three runs of a set share the machine (CONCURRENT), one core per human tile, 16 cores per yeast run.
# Truth: impg on the FastGA PAF from syng-offset-slack (h_paf, y_paf), linked into $W/out. -> $W/tables/*.tsv
set -euxo pipefail
source "$(dirname "$0")/config.sh"
log "start 01-runs"
for t in h_paf y_paf; do [ -e $W/out/$t ] || { ln -s $SO/out/$t $W/out/$t; ln -s $SO/out/$t.done $W/out/$t.done; }; done
export SYNG_EMIT_PROFILE=1 CONCURRENT="yes: main, max-skip 0 and max-skip 1 of the same set on separate core ranges"
run() { local name=$1 cores=$2 p=$3 win=$4; shift 4; [ -e $W/out/$name.done ] && { log "skip $name: done"; return; }
  WIN=$win P=$p CORES=$cores bash $S/query.sh $name "$@" > $W/logs/$name.log 2>&1 & PIDS[$name]=$!; log "launched $name on cores $cores, pid ${PIDS[$name]}"; }
declare -A PIDS
HW=$D/human-windows.tsv; HF=$D/human5.fa; HX=$SO/idx/human5/human5.syng
YW=$D/windows.tsv; YF=$D/yeast11-cer.fa; YX=$SO/idx/yeast11-cer/yeast11-cer.syng
run h_main 64-103 40 $HW $IMPG_MAIN $HF -a $HX --syng-max-chain-gap $GAP
run h_skip0 104-143 40 $HW $IMPG_SKIP $HF -a $HX --syng-max-chain-gap $GAP --syng-seed-max-skip 0
run h_skip1 144-183 40 $HW $IMPG_SKIP $HF -a $HX --syng-max-chain-gap $GAP --syng-seed-max-skip 1
run y_main 184-199 16 $YW $IMPG_MAIN $YF -a $YX --syng-max-chain-gap $GAP
run y_skip0 200-215 16 $YW $IMPG_SKIP $YF -a $YX --syng-max-chain-gap $GAP --syng-seed-max-skip 0
run y_skip1 216-231 16 $YW $IMPG_SKIP $YF -a $YX --syng-max-chain-gap $GAP --syng-seed-max-skip 1
nfail=0
for n in "${!PIDS[@]}"; do if wait ${PIDS[$n]}; then log "end $n: ok"; else log "ERROR $n failed, see $W/logs/$n.log"; nfail=$((nfail+1)); fi; done
[ $nfail -eq 0 ] || { log "ERROR $nfail runs failed"; exit 1; }
: > $W/tables/identity.tsv
for p in h_main:h_skip0:$HW y_main:y_skip0:$YW; do
  IFS=: read a b win <<< "$p"; ndiff=0
  for i in $(awk -F'\t' '$5=="tile"{print NR-1}' $win); do cmp -s $W/out/$a/$i.bed $W/out/$b/$i.bed || ndiff=$((ndiff+1)); done
  echo -e "$a\t$b\ttiles_differing\t$ndiff\tsha_$a\t$(cat $W/out/$a/*.bed | sha256sum | cut -c1-16)\tsha_$b\t$(cat $W/out/$b/*.bed | sha256sum | cut -c1-16)" | tee -a $W/tables/identity.tsv
done
for r in h_main h_skip0 h_skip1 y_main y_skip0 y_skip1; do
  echo -e "$r\t$(cat $W/out/$r/*.err | grep -o 'skip_matches=[0-9]*' | cut -d= -f2 | awk '{s+=$1} END{print s+0}')\t$(cat $W/out/$r/*.err | grep -o 'skip_ranges_capped=[0-9]*' | cut -d= -f2 | awk '{s+=$1} END{print s+0}')\t$(cat $W/out/$r/*.err | grep -o ' kept_seeds=[0-9]*' | cut -d= -f2 | awk '{s+=$1} END{print s+0}')"
done | sed '1i run\tskip_located_hits\tskip_ranges_capped\tkept_seeds' > $W/tables/skip_counters.tsv
cat $W/tables/skip_counters.tsv
python3 $S/score.py $HW $HF.fai $S/human5.groups h_paf $W/tables/human.tsv $W/out h_main h_skip0 h_skip1 h_paf
python3 $S/score.py $YW $D/yeast11.fa.fai $S/yeast11-cer.groups y_paf $W/tables/yeast-cer.tsv $W/out y_main y_skip0 y_skip1 y_paf
log "end 01-runs"
