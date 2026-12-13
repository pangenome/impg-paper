#!/usr/bin/env bash
# lambda01 forbids ptrace attach (yama ptrace_scope 1) and perf (perf_event_paranoid 4), so run the debug impg as a child
# of gdb on the full 176-haplotype chrV, dump the pass inputs (IMPG_DUMP_PASS_GFA), and once pass 2 has spent 60 s in
# step 1, interrupt it 5 times 20 s apart, printing the main-thread stack each time.
# Usage: stall-gdb.sh   (on lambda01, after the impg-dbg build)
set -euxo pipefail
W=/scratch/guarracino/tmp/impg-paper/smooth-stall; R=$W/run-gdb; B=$W/target-dbg/profiling/impg
IN=/scratch/guarracino/tmp/impg-paper/indels/y176/chrV/chrV.fa.gz
rm -rf $R; mkdir -p $R; cd $R
G=(-batch -ex "set pagination off" -ex "handle SIGPIPE nostop noprint" -ex run)
for i in 1 2 3 4 5; do G+=(-ex "echo == sample $i\n" -ex "thread 1" -ex "bt 30" -ex continue); done
IMPG_DUMP_PASS_GFA=$R taskset -c 64-95 gdb "${G[@]}" --args $B graph --sequence-files $IN -g $R/impg.gfa --temp-dir $R --deterministic -t 32 > gdb.out 2> graph.log &
until grep -q "pass-1100.gfa" graph.log; do sleep 10; done
sleep 60
P=$(pgrep -u "$USER" -f "^$(readlink -f $B) graph")  # gdb runs the canonical path
for i in 1 2 3 4 5; do kill -INT $P; sleep 20; done
grep -E "smooth-dbg" graph.log
