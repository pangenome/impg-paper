#!/usr/bin/env bash
# Build commit BUILD on cores 32-47 (if not empty), wait for the arena8 queue (PID WAITPID) to exit, then run RUNS with bench-cores.sh.
# Usage: queue-cores.sh WAITPID TAG [BUILD] (RUNS in the environment)
set -euxo pipefail
W=/tmp/impg-paper/partbench; cd $W
if [ -n "${3:-}" ]; then COMMITS=$3 taskset -c 32-47 ./build.sh > logs/build-$3.log 2>&1; fi
while kill -0 $1 2>/dev/null; do sleep 30; done
echo "[$(TZ=MST7 date '+%F %T MST')] queue $1 gone, load $(cut -d' ' -f1-3 /proc/loadavg)"
./bench-cores.sh > logs/bench-cores-$2.log 2>&1
grep '^BENCH\|^RUNFAIL' logs/bench-cores-$2.log; touch $W/queue-cores-$2.done
