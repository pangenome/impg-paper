#!/usr/bin/env bash
# Clean timings of the four SYNG seed settings (main 5, fixed 4, fixed 3, adaptive 4 then 3) on an idle tux node. The timings of lambda01 (s10)
# are not comparable: half of them ran beside the COSIGT alignments on the same cores.
# Yeast (cores 0-7) and human (cores 8-15) in parallel, one setting at a time, 8 threads on 8 physical cores, two rounds, the second in reverse order.
# Usage: 25-timing-tux.sh stage (lambda01: inputs to MOO) | run (tux: inputs to /scratch, then both sets) | run5 | one yeast|human ROUND LABEL CORES
set -euxo pipefail
MOO=/moosefs/guarracino/impg-paper/syng-timing; D=/scratch/guarracino/tmp/impg-paper/syng-timing; T=/scratch/guarracino/tmp/impg-paper/fair-tux; L=/scratch/guarracino/tmp/impg-paper/holdout
export TZ=Europe/Rome; log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
declare -A OPT=([main]="" [w4]="--syng-seed-walk-anchors 4 --syng-min-chain-ratio 0.1" [w3]="--syng-seed-walk-anchors 3 --syng-min-chain-ratio 0.1"
  [adaptive]="--syng-seed-walk-anchors 4 --syng-seed-rescue-anchors 3 --syng-min-chain-ratio 0.1"
  [w5]="--syng-seed-walk-anchors 5 --syng-min-chain-ratio 0.1" [adaptive54]="--syng-seed-walk-anchors 5 --syng-seed-rescue-anchors 4 --syng-min-chain-ratio 0.1"
  [adaptive53]="--syng-seed-walk-anchors 5 --syng-seed-rescue-anchors 3 --syng-min-chain-ratio 0.1")
case $1 in
stage)
  source "$(dirname "$0")/config.sh"; mkdir -p $MOO/bin $MOO/yeast $MOO/human $MOO/scripts
  cp $BASE $MOO/bin/impg.main; cp $ADAPT $MOO/bin/impg.adapt; rsync -aL $S/syng/sub48.syng* $FA48 $FA48.fai $S/regions/regions.bed $MOO/yeast/
  for b in $CH/regions/bed.*.bed; do c=$(basename $b .bed); c=${c#bed.}; mkdir -p $MOO/human/$c; cp $b $MOO/human/$c/regions.bed; rsync -aL $GH/fair/syng/$c/panel* $MOO/human/$c/; cat $GH/partitions/$c.fa.gz.fai $GH/graph-ref/$c.grch38.fa.gz.fai > $MOO/human/$c/fai; done
  log "staged $(du -sh $MOO | cut -f1)"; echo 0 > $MOO/staged;;
run)
  mkdir -p $D; rsync -a $MOO/ $D/; cd $D
  for x in main adapt; do printf '#!/bin/bash\nexec singularity -s exec -B /scratch %s/ubuntu2404 env LD_LIBRARY_PATH=%s/lib %s/bin/impg.%s "$@"\n' $T $L $D $x > $D/$x; chmod +x $D/$x; done
  for d in human/*/; do c=$(basename $d); cat $L/in/partitions/$c.fa.gz.fai $L/in/graph-ref/$c.grch38.fa.gz.fai | cmp - $d/fai; done   # same sequences as lambda01
  rm -f time.tsv; $D/adapt --version; log "load $(cat /proc/loadavg)"
  side() { for x in "1 main" "1 w4" "1 w3" "1 adaptive" "2 adaptive" "2 w3" "2 w4" "2 main"; do bash "$0" one $1 $x $2; done; }
  side yeast 0-7 & p1=$!; side human 8-15 & p2=$!; wait $p1; wait $p2
  log "end, load $(cat /proc/loadavg)"; cp time.tsv md5.tsv $MOO/; echo 0 > $D/done;;
run5)   # the settings that start from 5, after run, same cores and rounds
  while [ ! -s $D/done ]; do sleep 20; done; cd $D
  side() { for x in "1 w5" "1 adaptive54" "1 adaptive53" "2 adaptive53" "2 adaptive54" "2 w5"; do bash "$0" one $1 $x $2; done; }
  side yeast 0-7 & p1=$!; side human 8-15 & p2=$!; wait $p1; wait $p2; cp time.tsv md5.tsv $MOO/; echo 0 > $D/done5;;
one)
  set_=$2; r=$3; l=$4; cores=$5; O=$D/out/$set_.$l.$r; mkdir -p $O; b=$D/adapt; [ $l = main ] && b=$D/main; cd $D
  part() { local n=$1 reg=$2; shift 2
    /usr/bin/env time -f "$set_\t$l\t$r\t$n\tquery\t%e\t%U\t%S\t%M" -a -o time.tsv taskset -c $cores $b query "$@" -b $reg -d 10k -o bed -t 8 -v 1 > $O/$n.q.bed 2> $O/$n.q.err
    /usr/bin/env time -f "$set_\t$l\t$r\t$n\trefine\t%e\t%U\t%S\t%M" -a -o time.tsv taskset -c $cores $b refine "$@" -b $reg -d 10k --max-extension 0 --pansn-mode haplotype --support-output $O/$n.sup -t 8 -v 1 > $O/$n.r.tsv 2> $O/$n.r.err; }
  if [ $set_ = yeast ]; then part all yeast/regions.bed -a yeast/sub48.syng --sequence-files yeast/sub48.fa --syng-max-chain-gap 30000 ${OPT[$l]}
  else for d in human/*/; do c=$(basename $d); part $c $d/regions.bed -a $d/panel --sequence-files $L/in/partitions/$c.fa.gz $L/in/graph-ref/$c.grch38.fa.gz --syng-max-chain-gap 30000 ${OPT[$l]}; done; fi
  printf '%s\t%s\t%s\t%s\t%s\n' $set_ $l $r "$(cat $O/*.q.bed | sort | md5sum | cut -c1-32)" "$(cat $O/*.q.bed | wc -l)" >> md5.tsv; log "$set_ $l round $r done";;
esac
