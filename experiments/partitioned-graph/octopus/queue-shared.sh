#!/usr/bin/env bash
# Build impg C (shared rayon pool branch) on cores 32-47 now, then, once the arena8 queue (PID WAITPID) has exited,
# run C at t32 and t8 and #417 34be92a at t8 back to back on cores 0-31. Usage: queue-shared.sh C WAITPID
set -euxo pipefail
W=/tmp/impg-paper/partbench; C=$1; WAITPID=$2; cd $W
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
log "build $C start"; COMMITS=$C taskset -c 32-47 ./build.sh > logs/build-$C.log 2>&1; log "build $C end"
while kill -0 $WAITPID 2>/dev/null; do sleep 30; done
log "queue $WAITPID gone, load $(cut -d' ' -f1-3 /proc/loadavg)"
RUNS="$C:32:r1 $C:8:r1 34be92a:8:r3" ./bench.sh > logs/bench-$C.log 2>&1
log "runs end"; grep BENCH logs/bench-$C.log | grep -v '^+'
