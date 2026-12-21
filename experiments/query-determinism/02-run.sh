#!/usr/bin/env bash
# Rerun determinism of the r464 pilot graph command (genotype-human/54-holdout-run.sh impgd.graph with DET="", 89-rerun464.sh pilot)
# on impg 9d150ec, lambda01 cores 64-127 only, inputs = the lambda01 copy of the fair-run inputs (COSIGT minimap2 PAF, partitions, GRCh38, Flagger BED).
# Usage: 02-run.sh index                                   impg index of chr15 (bin-main, 8 threads)
#        02-run.sh one BUILD TAG REGION T CPUS [EXTRA...]  one query -> runs/TAG/REGION/{g.gfa,time,query.log,stats[,stages.tsv,debug.tsv]}
#        02-run.sh all                                     stage-dump runs (3 Hogwild, 3 --deterministic, 1 -t 1, in parallel), then timed runs alone
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/query-determinism; G=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human
R=$G/cosigt-run/results; FLAG=$R/metadata/flagger/flagger_blacklist.bed; S=$(cd "$(dirname "$0")" && pwd)
log() { echo "[$(date -Is)] $*" >&2; }
REGIONS="chr15_41380371_41402519 chr15_50423949_50528877"
case $1 in
index)
  [ -s $W/idx/chr15.done ] && exit 0; mkdir -p $W/idx; log "index chr15 start"
  taskset -c 64-71 $W/bin-main/impg index -a $R/minimap2/chr15/chr15.paf.gz -i $W/idx/chr15.impg -t 8; echo 0 > $W/idx/chr15.done; log "index chr15 end";;
one)
  B=$W/bin-$2; TAG=$3; r=$4; T=$5; CPUS=$6; shift 6; C=${r%%_*}; x=${r#*_}; ST=${x%_*}; EN=${x#*_}; O=$W/runs/$TAG/$r
  [ -s $O/done ] && { log "$TAG $r done before, kept"; exit 0; }
  [ ! -e $O ] || { log "$O exists without done: remove it after a dry-run look"; exit 1; }
  mkdir -p $O/tmp; export PATH=$B:$PATH TMPDIR=$O/tmp
  if [ "$(basename $B)" = bin-dump ]; then mkdir -p $O/stages $O/debug; export IMPG_STAGE_DUMP=$O/stages; set -- "$@" --debug-dir $O/debug; fi
  log "start $TAG $r: impg $(md5sum < $B/impg | cut -c1-8), -t $T, CPUs $CPUS, extra: $*"
  taskset -c $CPUS /usr/bin/time -f '%e\t%U\t%S\t%M' -o $O/time $B/impg query -a $R/minimap2/$C/$C.paf.gz -i $W/idx/$C.impg -r "grch38#1#$C:$ST-$EN" \
    --no-merge --exclude-bed $FLAG --pair-merge 200000 --span-flanks 1000 \
    --sequence-files $G/partitions/$C.fa.gz $G/graph-ref/$C.grch38.fa.gz -o gfa --force-large-region -O $O/g.gfa -t $T -v 1 "$@" > $O/query.log 2>&1
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$TAG" "$r" "$(md5sum < $O/g.gfa | cut -c1-12)" "$(grep -c '^S' $O/g.gfa)" "$(grep -c '^L' $O/g.gfa)" "$(tail -1 $O/time)" > $O/stats
  if [ -n "${IMPG_STAGE_DUMP:-}" ]; then
    (cd $O/stages; for f in *; do printf '%s\t%s\t%s\n' "$f" "$(md5sum < $f | cut -c1-12)" "$(grep -c '^S' $f || [ $? = 1 ])"; done) > $O/stages.tsv
    (cd $O/debug; for f in raw.paf filtered.paf combined.fa; do printf '%s\t%s\t%s\t%s\n' "$f" "$(md5sum < $f | cut -c1-12)" "$(sort $f | md5sum | cut -c1-12)" "$(wc -l < $f)"; done) > $O/debug.tsv
    rm -f $O/stages/* $O/debug/*; rmdir $O/stages $O/debug
  fi
  grep -o '\[sort\] [A-Za-z]* path SGD' $O/query.log | sort | uniq -c | tr '\n' ' ' > $O/sortmode; rmdir $O/tmp
  echo 0 > $O/done; log "end $TAG $r: $(cat $O/stats), sort: $(cat $O/sortmode)";;
all)
  bash $0 index
  # stage dumps: 3 Hogwild (default), 3 --deterministic, 1 -t 1, 7 jobs at once, 8 cores each (64-119)
  for r in $REGIONS; do for k in 1 2 3; do echo "dump dump.hog.$k $r 8"; echo "dump dump.det.$k $r 8 --deterministic"; done; echo "dump dump.t1.1 $r 1"; done > $W/dump.jobs
  for r in $REGIONS; do
    j=0; P=(); while read -r b t rr th e; do [ $rr = $r ] || continue; c0=$((64 + 8 * j)); j=$((j + 1))
      bash $0 one $b $t $rr $th $c0-$((c0 + 7)) $e & P+=($!); done < $W/dump.jobs
    for p in "${P[@]}"; do wait $p; done; done
  # timed: default and --deterministic alternated, alone on cores 64-71, 3 each
  for k in 1 2 3; do for r in $REGIONS; do
    bash $0 one main time.hog.$k $r 8 64-71
    bash $0 one main time.det.$k $r 8 64-71 --deterministic
  done; done
  log "all runs done";;
*) log "unknown mode $1"; exit 1;;
esac
