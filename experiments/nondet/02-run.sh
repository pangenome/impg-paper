#!/usr/bin/env bash
# Rerun determinism of `impg query -o gfa` (pggb engine) on octopus06, the fair-run command of genotype-human/32-fair.sh (impg.region).
# Usage: 02-run.sh index                      impg indexes of COSIGT's chr15, chr16 minimap2 PAFs (bin-main, 8 threads)
#        02-run.sh one BUILD TAG REGION T CPUS [EXTRA...]   one query, output runs/TAG/REGION/{g.gfa,time,query.log,stats}
#        02-run.sh all                        every run of the README table (done-files skip runs made before)
set -euxo pipefail
N=/scratch/guarracino/tmp/impg-paper/nondet; I=$N/in; S=$(cd "$(dirname "$0")" && pwd)
log() { echo "[$(date -Is)] $*" >&2; }
REGIONS="chr15_41380371_41402519 chr15_50423949_50528877 chr16_70701860_71230722"
case $1 in
index)
  for c in chr15 chr16; do
    [ -s $N/idx/$c.done ] && continue; mkdir -p $N/idx
    log "index $c start"; LD_LIBRARY_PATH=$N/bin-main/deps-lib $N/bin-main/impg index -a $I/$c.paf.gz -i $N/idx/$c.impg -t 8; echo 0 > $N/idx/$c.done; log "index $c end"
  done;;
one)
  B=$N/bin-$2; TAG=$3; r=$4; T=$5; CPUS=$6; shift 6; C=${r%%_*}; x=${r#*_}; ST=${x%_*}; EN=${x#*_}; O=$N/runs/$TAG/$r
  [ -s $O/done ] && { log "$TAG $r done before"; exit 0; }
  rm -rf $O; mkdir -p $O; export PATH=$B:$PATH LD_LIBRARY_PATH=$B/deps-lib TMPDIR=$O/tmp; mkdir -p $TMPDIR
  [ -z "${DUMP:-}" ] || { mkdir -p $O/stages; export IMPG_STAGE_DUMP=$O/stages; }
  log "start $TAG $r: $(cat $B/BUILD.txt), -t $T, CPUs $CPUS, extra: $*"
  taskset -c $CPUS python3 -I $S/gtime.py $O/time $B/impg query -a $I/$C.paf.gz -i $N/idx/$C.impg -r "grch38#1#$C:$ST-$EN" \
    --no-merge --exclude-bed $I/flagger_blacklist.bed --pair-merge 200000 --span-flanks 1000 \
    --sequence-files $I/$C.fa.gz $I/$C.grch38.fa.gz -o gfa --force-large-region -O $O/g.gfa -t $T -v 1 "$@" > $O/query.log 2>&1
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$TAG" "$r" "$(md5sum < $O/g.gfa | cut -c1-12)" "$(grep -c '^S' $O/g.gfa)" "$(grep -c '^L' $O/g.gfa)" "$(tail -1 $O/time)" > $O/stats
  if [ -n "${DUMP:-}" ]; then (cd $O/stages; for f in *; do printf '%s\t%s\t%s\n' "$f" "$(md5sum < $f | cut -c1-12)" "$(grep -c '^S' $f || [ $? = 1 ])"; done) > $O/stages.tsv; rm -f $O/stages/*; fi
  rm -rf $TMPDIR; echo 0 > $O/done; log "end $TAG $r: $(cat $O/stats)";;
all)
  bash $0 index
  # untimed in parallel: the 15 -t 1 runs at once on NUMA nodes 2-3 (24 CPUs)
  for k in 1 2 3 4 5; do for r in $REGIONS; do echo "main t1.$k $r 1 12-23,36-47"; done; done | xargs -P 15 -L 1 bash $0 one &
  P1=$!
  # stage dumps, -t 8 default and --deterministic, on NUMA node 1
  for k in 1 2 3 4 5; do for r in $REGIONS; do
    DUMP=1 bash $0 one dump dump.t8.$k $r 8 6-9,30-33
    DUMP=1 bash $0 one dump dump.det.$k $r 8 6-9,30-33 --deterministic
  done; done &
  P2=$!
  # timed: -t 8 default and --deterministic alternated, alone on NUMA node 0 (4 cores + SMT siblings, as one fair-run job)
  for k in 1 2 3 4 5; do for r in $REGIONS; do
    bash $0 one main t8.$k $r 8 0-3,24-27
    bash $0 one main det.$k $r 8 0-3,24-27 --deterministic
  done; done
  wait $P1; wait $P2; log "all runs done";;
dbg)
  r=chr15_41380371_41402519
  for k in 1 2 3 4 5; do mkdir -p $N/dbg/$k; bash $0 one main dbg.$k $r 8 12-23,36-47 --deterministic --debug-dir $N/dbg/$k; done
  for f in raw.paf filtered.paf combined.fa; do echo "$f $(for k in 1 2 3 4 5; do md5sum < $N/dbg/$k/$f | cut -c1-12; done | sort | uniq -c | tr '\n' ' ')"; done > $N/dbg/md5.txt
  # sorted lines: same records in another order count as equal
  for f in raw.paf filtered.paf; do echo "$f sorted $(for k in 1 2 3 4 5; do sort $N/dbg/$k/$f | md5sum | cut -c1-12; done | sort | uniq -c | tr '\n' ' ')"; done >> $N/dbg/md5.txt
  cat $N/dbg/md5.txt;;
esac
# debug-dir runs (coordinator, 2026-12-18): FastGA raw PAF and sweepga-filtered PAF md5 over 5 -t 8 --deterministic runs, small region
# bash 02-run.sh dbg   (after the case above; kept as a separate entry point)
