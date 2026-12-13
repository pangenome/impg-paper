#!/usr/bin/env bash
# Timing on one idle host (tux08): wall, user, system time and peak RSS with /usr/bin/time, rounds interleaved a,b,c.
#   repro (PR #7 body, 8 threads x 50,000 lines), repro32 (32 threads x 500,000 lines), repro32L (32 x 5,000,000):
#     ONEcode o1 b06bbf5, o2 PR #7, o3 ae38ddc, 15 rounds
#   PAFtoALN -T8 and -T32 on aic_asg, y9, y9x8 and y9x32 (y9.paf 8 and 32 times), variants a, b, c, 10 rounds
# Wall time from date +%s%N (ns); user, system and peak RSS from /usr/bin/time (10 ms resolution).
# Pinning with taskset: 8 threads on cpus 0-7, 32 threads on cpus 0-15,24-39 (32 physical cores, both sockets, no SMT sibling).
set -euxo pipefail
W=${W:-/scratch/guarracino/tmp/impg-paper/onelib-race}; B=$W/bin; IN=$W/in; R=$W/res/time; mkdir -p $R
export TMPDIR=$R/tmp; mkdir -p $TMPDIR
log() { echo "[$(date '+%F %T %Z')] $*"; }
load=$(cut -d' ' -f1 /proc/loadavg)
log "start 04-time on $(hostname), load $(cat /proc/loadavg), top: $(ps -eo pcpu,comm --sort=-pcpu | sed -n 2,4p | tr -s ' ' | tr '\n' ';')"
awk -v l=$load 'BEGIN {exit !(l < 2)}' || { log "host not idle (load $load), stop"; exit 1; }
[ -s $IN/y9x8.paf ] || for i in $(seq 1 8); do cat $IN/y9.paf; done > $IN/y9x8.paf
[ -s $IN/y9x32.paf ] || for i in $(seq 1 32); do cat $IN/y9.paf; done > $IN/y9x32.paf
log "y9x8.paf $(wc -l < $IN/y9x8.paf) records, y9x32.paf $(wc -l < $IN/y9x32.paf) records"
C8=0-7; C32=0-15,24-39
out=$W/res/time.tsv; [ ! -e $out ] || mv $out $W/res/time.$(date +%s).old.tsv; echo -e "bench\tvariant\tthreads\tround\trc\twall_s\tuser_s\tsys_s\tmaxrss_kb" > $out
run() {  # bench variant threads round cpus cmd...
  local bench=$1 v=$2 t=$3 r=$4 cpus=$5; shift 5; local rc=0
  local t0=$(date +%s%N)
  taskset -c $cpus /usr/bin/time -f "%U %S %M" -o $R/t.txt "$@" > /dev/null 2> $R/err.txt || rc=$?
  local t1=$(date +%s%N)
  [ $rc = 0 ] || cp $R/err.txt $R/fail.$bench.$v.T$t.r$r.err
  echo -e "$bench\t$v\t$t\t$r\t$rc\t$(awk -v a=$t0 -v b=$t1 'BEGIN {printf "%.4f", (b-a)/1e9}')\t$(tail -1 $R/t.txt | tr ' ' '\t')" >> $out
}
for r in $(seq 1 15); do for v in o1 o2 o3; do
  run repro $v 8 $r $C8 $B/repro.$v $R/repro.1tst
  run repro32 $v 32 $r $C32 $B/repro32.$v $R/repro32.1tst
  run repro32L $v 32 $r $C32 $B/repro32L.$v $R/repro32L.1tst
done; done
log "repro done"
for r in $(seq 1 10); do for v in a b c; do
  for c in "aic_asg AIC_0 ASG_0" "y9 y9 y9" "y9x8 y9 y9" "y9x32 y9 y9"; do set -- $c
    for t in 8 32; do cp $IN/$1.paf $R/p.paf; rm -f $R/p.1aln
      run PAFtoALN.$1 $v $t $r $([ $t = 8 ] && echo $C8 || echo $C32) $B/PAFtoALN.$v -T$t $R/p $IN/$2.1gdb $IN/$3.1gdb
    done; done; done; done
log "PAFtoALN done"
python3 - $out <<'PY'
import sys, csv, statistics as st
rows=list(csv.DictReader(open(sys.argv[1]), delimiter="\t")); g={}
for x in rows: g.setdefault((x["bench"],x["threads"],x["variant"]),[]).append(x)
print("bench\tthreads\tvariant\truns\tfailed\tmedian_wall_s\tmedian_user_s\tmedian_sys_s\tmedian_maxrss_kb")
for k in sorted(g):
    ok=[x for x in g[k] if x["rc"]=="0"]; f=len(g[k])-len(ok)
    m=lambda c: st.median(float(x[c]) for x in ok) if ok else float("nan")
    print(f"{k[0]}\t{k[1]}\t{k[2]}\t{len(g[k])}\t{f}\t{m('wall_s'):.4f}\t{m('user_s'):.3f}\t{m('sys_s'):.3f}\t{m('maxrss_kb'):.0f}")
PY
log "end 04-time, load $(cat /proc/loadavg)"
