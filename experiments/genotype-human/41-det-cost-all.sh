#!/usr/bin/env bash
# True cost of impg query --deterministic at -t 8 on all 326 CMRG regions (user 2026-12-18: graph.det 6.004 h < graph.fair 6.513 h).
# One idle tux node, local /scratch copy (tux-local.sh), cores 24-39,72-87, 4 jobs x 8 threads as 32-fair.sh, impg fa5e9760.
# Each job is one region (largest first) and runs the fair-run query 4 times in a row: plain.1, det.1, plain.2, det.2,
# so both modes see the same neighbours. wait4 timer per run (as GNU time), GFA fingerprint (det-gfa_fp.py) per run, GFA removed after.
# Usage (on the tux node): 41-det-cost-all.sh run | job REGION
# Output: fair/detcost/time.tsv (region, run, exit, wall s, user s, sys s, peak RSS KiB, CPUs), fair/detcost/fp.tsv, logs/
set -euxo pipefail
L=/scratch/guarracino/tmp/impg-paper/fair-tux; W=$L/in; R=$W/cosigt-run/results; B=$L/wrap/impg; D=$L/fair/detcost
S=$L/scripts; CPUS=24-39,72-87; T=8; NJ=4
log() { echo "[$(date -Is)] $*" >&2; }
# tux05 (Debian 11) has no GNU time: the same numbers from wait4 (wall s, user s, sys s, peak RSS KiB of the largest process)
TIMER='import os, sys, time
t = time.time(); p = os.fork()
if p == 0: os.execvp(sys.argv[2], sys.argv[2:])
_, st, ru = os.wait4(p, 0); w = time.time() - t
open(sys.argv[1], "w").write(f"{w:.2f}\t{ru.ru_utime:.2f}\t{ru.ru_stime:.2f}\t{ru.ru_maxrss}\n"); sys.exit(os.waitstatus_to_exitcode(st))'
if [ "$1" = run ]; then
  mkdir -p $D/idx $D/logs $D/work; : > $D/time.tsv; : > $D/fp.tsv
  log "start det cost: $(hostname -s), cores $CPUS, $NJ jobs x $T threads, impg $($B --version) md5 $(md5sum < $L/impg/impg | cut -c1-8)"
  for C in $(cut -f1 $W/scripts/resources/cmrgs_refined.hprcy1.bed | sort -uV); do
    taskset -c $CPUS $B index -a $R/minimap2/$C/$C.paf.gz -i $D/idx/$C.impg -t $T > $D/logs/index.$C.log 2>&1
  done
  log "indexes built: $(ls $D/idx | wc -l)"
  awk '{print $3 - $2, $1 "_" $2 "_" $3}' $W/scripts/resources/cmrgs_refined.hprcy1.bed | sort -k1,1nr | cut -d' ' -f2 |
    taskset -c $CPUS xargs -P $NJ -I{} bash $S/41-det-cost-all.sh job {}
  log "end det cost: $(wc -l < $D/time.tsv) runs, $(awk '$3 != 0' $D/time.tsv | wc -l) failed"
  exit 0
fi
r=$2; C=${r%%_*}; x=${r#*_}; ST=${x%_*}; EN=${x#*_}; O=$D/work/$r; mkdir -p $O; cd $O
for n in plain.1 det.1 plain.2 det.2; do
  e=""; case $n in det*) e=--deterministic;; esac; rc=0
  python3 -I -c "$TIMER" $n.time $B query -a $R/minimap2/$C/$C.paf.gz -i $D/idx/$C.impg -r "grch38#1#$C:$ST-$EN" $e --no-merge --exclude-bed $R/metadata/flagger/flagger_blacklist.bed --pair-merge 200000 --span-flanks 1000 --sequence-files $W/partitions/$C.fa.gz $W/graph-ref/$C.grch38.fa.gz -o gfa --force-large-region -O $n.gfa -t $T -v 1 > $n.log 2>&1 || rc=$?
  printf '%s\t%s\t%s\t%s\t%s\n' "$r" "$n" "$rc" "$(tail -1 $n.time)" "$(taskset -cp $$ | sed 's/.*: //')" >> $D/time.tsv
  [ $rc -eq 0 ] && printf '%s\t%s\t%s\n' "$r" "$n" "$(python3 -I $S/det-gfa_fp.py $n.gfa | cut -d' ' -f2-)" >> $D/fp.tsv
  log "$r $n: exit $rc, wall/user/sys/RSS $(tail -1 $n.time | tr '\t' ' ')"; rm -f $n.gfa $n.time
done
