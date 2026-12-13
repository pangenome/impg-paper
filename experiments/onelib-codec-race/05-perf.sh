#!/usr/bin/env bash
# perf on tux08 after 04-time.sh: where does the time of ours (b, o2) and Richard's (c, o3) go?
# perf stat (task-clock, context switches, cpu migrations) 5 repeats, and perf record -g 1 run, of
#   repro32L (32 threads x 5,000,000 lines) for o1, o2, o3 and PAFtoALN -T32 on y9x32 for b, c (a can abort); same pinning as 04-time.sh.
# Reports the share of samples in lock functions (pthread_mutex_*, __lll_lock_wait, futex*) per binary.
set -euxo pipefail
W=${W:-/scratch/guarracino/tmp/impg-paper/onelib-race}; B=$W/bin; IN=$W/in; R=$W/res/perf; mkdir -p $R
export TMPDIR=$R/tmp; mkdir -p $TMPDIR
log() { echo "[$(date '+%F %T %Z')] $*"; }
log "start 05-perf on $(hostname), load $(cat /proc/loadavg), $(perf --version)"
C32=0-15,24-39
out=$W/res/perf.tsv; echo -e "bench\tvariant\ttask_clock_ms\tcontext_switches\tcpu_migrations\tlock_sample_pct\ttop5_symbols" > $out
one() {  # bench variant cmd...
  local bench=$1 v=$2; shift 2
  [ "$bench" = repro32L ] || { cp $IN/y9x32.paf $R/p.paf; }
  perf stat -r 5 -x, -e task-clock,context-switches,cpu-migrations -o $R/stat.$bench.$v.txt taskset -c $C32 "$@" > /dev/null 2> $R/stat.$bench.$v.err
  perf record -q -g -o $R/rec.$bench.$v.data taskset -c $C32 "$@" > /dev/null 2> $R/rec.$bench.$v.err
  perf report -q -i $R/rec.$bench.$v.data --no-children --sort symbol --stdio -g none 2> /dev/null | awk 'NF && $1 ~ /%$/' > $R/report.$bench.$v.txt
  local tc=$(awk -F, '$3=="task-clock" {print $1}' $R/stat.$bench.$v.txt) cs=$(awk -F, '$3=="context-switches" {print $1}' $R/stat.$bench.$v.txt) mg=$(awk -F, '$3=="cpu-migrations" {print $1}' $R/stat.$bench.$v.txt)
  local lk=$(awk '/pthread_mutex|lll_lock|futex/ {gsub("%","",$1); s+=$1} END {printf "%.2f", s}' $R/report.$bench.$v.txt)
  local top=$(head -5 $R/report.$bench.$v.txt | awk '{printf "%s %s; ", $1, $3}')
  echo -e "$bench\t$v\t$tc\t$cs\t$mg\t$lk\t$top" >> $out
}
for v in o1 o2 o3; do one repro32L $v $B/repro32L.$v $R/r.1tst; done
for v in b c; do one PAFtoALN.y9x32 $v $B/PAFtoALN.$v -T32 $R/p $IN/y9.1gdb $IN/y9.1gdb; done
cat $out
log "end 05-perf"
