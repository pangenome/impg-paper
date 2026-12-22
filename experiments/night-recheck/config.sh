# Recheck of 2026-12-21 night. Work directory on moosefs, seen by lambda01, octopus and tux.
N=/moosefs/guarracino/tmp/impg-paper/night-recheck
MAIN=de8d3a93edb02449a28bdd0afc572382b0371e64      # impg main (sweepga 5e09ea7, FastGA f43c3a3)
TPAB=e5440373f15cb8574465a9ca311d31c0dfe87fd5      # feat/tpa-record-offsets with main merged
declare -A BIN=([old]=/moosefs/guarracino/tmp/impg-paper/hprc-index/build-9d150ec/target/release/impg [main]=$N/build-${MAIN:0:7}/target/release/impg [tpab]=$N/build-${TPAB:0:7}/target/release/impg)
TIME=/moosefs/guarracino/tmp/impg-paper/hprc-index/shredtools-env/bin/time
export TZ=Europe/Rome
log() { echo "[$(date '+%F %T %Z')] $*"; }
