#!/usr/bin/env bash
# Heap profile of vcfwave b6f022c on a slice: build with -g (11-build-vcflib.sh, CFLAGS/CXXFLAGS read by cmake), then valgrind massif
# at -t 1 and -t 24, ms_print of each. Massif replaces malloc, so it shows live heap only, not glibc arena retention.
# Usage: 04-massif.sh SCRIPTS OUT_DIR SLICE.vcf
set -euxo pipefail
export TZ=CET-1   # the laptop zone (CET, UTC+1)
S=$1; O=$2; I=$3; B=$O/vcflib-b6f022c-g; VG=$HOME/.guix-profile/bin
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start 04-massif: slice $I ($(grep -vc '^#' "$I") records), valgrind $($VG/valgrind --version)"
[ -d "$B/.git" ] || git clone -q /moosefs/guarracino/tmp/impg-paper/vcflib-ab/vcflib-b6f022c "$B"
[ -x "$B/build/vcfwave" ] || CFLAGS=-g CXXFLAGS=-g bash "$S/11-build-vcflib.sh" b6f022c "$B" > "$O/build.b6f022c-g.log" 2>&1
grep -q 'CMAKE_CXX_FLAGS:STRING=-g' "$B/build/CMakeCache.txt" || { log "build lacks -g"; exit 1; }
for t in 1 24; do
  log "massif -t $t"
  $VG/valgrind --tool=massif --threshold=0.5 --massif-out-file="$O/massif.t$t.out" "$B/build/vcfwave" -t $t --quiet -p 0,19,39,3,39,3 "$I" > "$O/massif.t$t.vcf" 2> "$O/massif.t$t.log"
  $VG/ms_print --threshold=0.5 "$O/massif.t$t.out" > "$O/massif.t$t.txt"
  log "massif -t $t: peak $(grep -o 'mem_heap_B=[0-9]*' "$O/massif.t$t.out" | cut -d= -f2 | sort -n | tail -1) B, output md5 $(md5sum < "$O/massif.t$t.vcf" | cut -c1-12)"
done
log "end 04-massif"
