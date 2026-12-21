#!/usr/bin/env bash
# MAL1.core (S288C#0#chrVII:1070456-1078832) refine on impg main 9d150ec (new) vs 06b0462 (seq) and 6ac82b0 (joint, #415).
# 1) refine of the three builds on SYNG (--syng-max-chain-gap 30000), paf.cer and paf.all, -d 10k, 3 repeats each, -t 16 on cores 64-79.
# 2) chain-gap effect on new: SYNG refine with --syng-max-chain-gap 5k..50k and --no-merge; paf.cer refine with -d 10k..30k.
# 3) impg query -o bed of the refined SYNG and PAF windows on both inputs (-d 10k and --no-merge): per-haplotype homolog pieces.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
NEWC=9d150ec                                                # impg origin/main, 2026-12-21
NEW=$B/impg-9d150ec/target/release/impg
test "$(git -C $B/impg-9d150ec rev-parse --short=7 HEAD)" = $NEWC
test "$(git -C $B/impg-9d150ec status --short | wc -l)" = 0
THREADS=16; CORES=64-79
O=$W/out/mal1core; mkdir -p $O
BED=$O/region.bed; grep -P '\tMAL1.core$' $W/out/regions.bed > $BED
TSV=$O/runs.tsv; printf "run\trep\texit\twall_s\tuser_s\tmax_rss_kib\tout_md5\tsupport_md5\n" > $TSV
log "start mal1core: $(cat $BED); new $NEWC, seq $(git -C $W/seq rev-parse --short=7 HEAD), joint $(git -C $W/joint rev-parse --short=7 HEAD); load $(cut -d' ' -f1-3 /proc/loadavg)"
run() { # run <name> <rep> <binary> <impg refine args...>
  local name=$1 rep=$2 bin=$3; shift 3
  local p=$O/$name.rep$rep rc=0
  log "run $name rep $rep: $bin refine $*"
  /usr/bin/time -f '%e\t%U\t%M' -o $p.time taskset -c $CORES $bin refine "$@" -b $BED --pansn-mode haplotype \
    --support-output $p.support.bed -t $THREADS > $p.tsv 2> $p.err || rc=$?
  printf "%s\t%s\t%s\t%s\t%s\t%s\n" $name $rep $rc "$(tail -1 $p.time)" "$(md5sum < $p.tsv | cut -d' ' -f1)" "$(md5sum < $p.support.bed | cut -d' ' -f1)" >> $TSV
  log "end $name rep $rep: exit $rc, $(grep -v '^#' $p.tsv), support $(cut -f1 $p.support.bed | cut -d'#' -f1-2 | tr '\n' ' ')"
  [ $rc -eq 0 ]
}
SY="-a $SYNG --sequence-files $SFA"
PC="-a $PAF -i $IDX --sequence-files $FA --subset-sequence-list $CER"
PA="-a $PAF -i $IDX --sequence-files $FA"
for rep in 1 2 3; do
  for b in seq joint new; do
    case $b in seq) bin=$SEQB ;; joint) bin=$JOINT ;; new) bin=$NEW ;; esac
    run $b.syng $rep $bin $SY --syng-max-chain-gap $GAP -d $D -v 1
    run $b.paf.cer $rep $bin $PC -d $D -v 1
    run $b.paf.all $rep $bin $PA -d $D -v 1
  done
done
run new.syng debug $NEW $SY --syng-max-chain-gap $GAP -d $D -v 2
run new.paf.cer debug $NEW $PC -d $D -v 2
for r in {seq,joint,new}.{syng,paf.cer,paf.all}; do
  for rep in 2 3; do cmp $O/$r.rep1.tsv $O/$r.rep$rep.tsv && cmp $O/$r.rep1.support.bed $O/$r.rep$rep.support.bed; done
  cp $O/$r.rep1.tsv $O/$r.tsv; cp $O/$r.rep1.support.bed $O/$r.support.bed
done
grep -o 'Evaluated [0-9]* of [0-9]* flank pairs.*' $O/new.*.repdebug.err > $O/new.pairs.txt
# Chain-gap effect: SYNG chain gap sweep and --no-merge, PAF merge-distance sweep (new build, one run each)
for g in 5000 10000 15000 20000 25000 30000 50000; do run new.syng.gap$g 1 $NEW $SY --syng-max-chain-gap $g -d $D -v 1; done
run new.syng.nomerge 1 $NEW $SY --syng-max-chain-gap $GAP --no-merge -v 1
for d in 10k 15k 20k 22k 25k 30k; do run new.paf.cer.d$d 1 $NEW $PC -d $d -v 1; done
# Per-haplotype homolog pieces on the refined SYNG and PAF windows
for w in syng paf.cer; do
  win=$(grep -v '^#' $O/new.$w.tsv | awk '{print $1":"$2"-"$3}')
  for m in "-d $D" "--no-merge"; do
    tag=$w.win.$( [ "$m" = "--no-merge" ] && echo nomerge || echo d10k )
    log "query $tag on $win"
    taskset -c $CORES $NEW query $SY --syng-max-chain-gap $GAP -r $win -o bed $m -t $THREADS > $O/q.syng.$tag.bed 2> $O/q.syng.$tag.err
    taskset -c $CORES $NEW query $PC -r $win -o bed $m -t $THREADS > $O/q.paf.cer.$tag.bed 2> $O/q.paf.cer.$tag.err
    log "query $tag: syng $(wc -l < $O/q.syng.$tag.bed) rows, paf.cer $(wc -l < $O/q.paf.cer.$tag.bed) rows"
  done
done
python3 -I $W/scripts/08-summary.py $O
log "end mal1core; load $(cut -d' ' -f1-3 /proc/loadavg)"
