#!/usr/bin/env bash
# Pilot rerun with impg 4c9ab4f1 (user 2026-12-16): the 5 pilot samples at 30X, all 326 CMRG regions, the impg graph path and the
# impg SYNG path, and COSIGT's own genotyping on the same inputs for its step times. Every stage writes F/logs/STAGE.done with
# its exit code. Run detached: nohup setsid bash 17-rerun.sh STAGE CORES > F/logs/STAGE.log 2>&1 &
#   graph   impg index of COSIGT's PAFs, 326 region graphs (05-graph-region.sh GRAPH_ONLY=1 via 08-graph-all.sh), prep
#           (bwa-mem2 index, target path), then 1,630 region-sample pairs (16-graph-pair.sh), largest regions first; pack-tsv
#           against proj checked on HG00438 in 5 regions (PROJ_CHECK)
#   syng    06-syng.sh per chromosome, default candidate rule, the pilot SYNG indexes, impg 4c9ab4f1 map and genotype-infer
#   cosigt  04-cosigt-inputs.sh genotype (COSIGT 4b345e6 PGGB to cosigt on the pilot samples)
#   score   07-score.py and 18-tables.py
# Usage: FULL=1 FULL_SAMPLES="HG00438 HG00621 HG00673 HG00733 HG00735" 17-rerun.sh STAGE CORES   (CORES = taskset list)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
STAGE=$1; CPUS=$2; N=$(taskset -c "$CPUS" nproc)
[ -n "${FULL:-}" ] && [ "$SAMPLES" = "$PILOT" ] || { log "run with FULL=1 FULL_SAMPLES=\"$PILOT\""; exit 1; }
export FULL FULL_SAMPLES
log "start rerun stage $STAGE: impg $IMPG_BIN ($("$IMPG_BIN" --version)), samples $SAMPLES, cores $CPUS ($N)"
case $STAGE in
graph)
  GRAPH_ONLY=1 bash "$S/08-graph-all.sh" "$CPUS"   # regions with graph.done are kept
  ng=$(ls "$GRAPH"/*/graph.done | wc -l); log "graphs: $ng of 326, failed: $(cat "$GRAPH/failed.tsv" 2>/dev/null | wc -l)"
  [ "$ng" -eq 326 ] || { log "graphs missing, stop before the pairs"; exit 1; }
  cut -f1-3 "$GRAPH/order.tsv" | tr '\t' '_' | taskset -c "$CPUS" xargs -P "$N" -I{} bash -c '[ -s "'"$GRAPH"'/{}/prep.done" ] || bash "'"$S"'/16-graph-pair.sh" prep {} > "'"$GRAPH"'/{}.prep.log" 2>&1 || echo -e "{}\tprep\t$?" >> "'"$GRAPH"'/failed.tsv"'
  CHECK="chr16_2532529_2682668 chr10_101354033_101557321 chr15_41380371_41402519 chr22_42122284_42152960 chr12_50110926_50121939"
  for r in $(cut -f1-3 "$GRAPH/order.tsv" | tr '\t' '_'); do for s in $SAMPLES; do echo "$r $s"; done; done > "$GRAPH/pairs.txt"
  taskset -c "$CPUS" xargs -P "$N" -L 1 bash -c 'r=$0; s=$1; d="'"$GRAPH"'/$r"; [ -s "$d/$s.done" ] && exit 0
    pc=""; [ "$s" = HG00438 ] && [[ " '"$CHECK"' " == *" $r "* ]] && pc=1
    PROJ_CHECK=$pc bash "'"$S"'/16-graph-pair.sh" pair "$r" "$s" > "$d/$s.log" 2>&1 || echo -e "$r\t$s\tpair\t$?" >> "'"$GRAPH"'/failed.tsv"' < "$GRAPH/pairs.txt"
  log "pairs done: $(ls "$GRAPH"/*/*.done | grep -cvE '/(graph|prep|done)\.done$|cosigt\.done$') of $(wc -l < "$GRAPH/pairs.txt"), failed rows: $(cat "$GRAPH/failed.tsv" 2>/dev/null | wc -l)"
  ;;
syng)
  T=8; L=$((N / T))
  cut -f1 "$RES/cmrgs_refined.hprcy1.bed" | sort -uV | taskset -c "$CPUS" xargs -P "$L" -I{} bash -c 'mkdir -p "'"$SYNGD"'"; SYNG_RULES=default bash "'"$S"'/06-syng.sh" {} '"$T"' > "'"$SYNGD"'/{}.log" 2>&1 || echo -e "{}\tsyng\t$?" >> "'"$SYNGD"'/failed.tsv"'
  log "syng: $(ls "$SYNGD"/*/*.syng.done | wc -l) chromosome-samples done, failed: $(cat "$SYNGD/failed.tsv" 2>/dev/null | wc -l)"
  ;;
cosigt) bash "$S/04-cosigt-inputs.sh" genotype "$CPUS";;
score)
  mkdir -p "$F/score"
  taskset -c "$CPUS" python3 -I "$S/07-score.py" "$F/score/rerun.score.tsv" "$N" > "$F/score/rerun.score.log" 2>&1
  python3 -I "$S/18-tables.py" "$F/score/rerun.score.tsv" "$S/tables/rerun" > "$F/score/rerun.tables.log" 2>&1
  ;;
*) log "unknown stage $STAGE"; exit 1;;
esac
log "end rerun stage $STAGE"
