#!/usr/bin/env bash
# Candidate fixes on vcflib b6f022c src/vcfwave.cpp, one clone and build each (11-build-vcflib.sh), patch saved as OUT/fix-NAME.patch:
#   mmap: mallopt(M_MMAP_THRESHOLD, 128 KiB) keeps the 4 MiB WFA2 segments in mmap, so free returns them to the OS;
#   arena1: mallopt(M_ARENA_MAX, 1), one malloc arena for all threads.
# Usage: 05-fix.sh SCRIPTS OUT
set -euxo pipefail
export TZ=CET-1   # the laptop zone (CET, UTC+1)
S=$1; O=$2; SRC=/moosefs/guarracino/tmp/impg-paper/vcflib-ab/vcflib-b6f022c
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
for v in mmap:'mallopt(M_MMAP_THRESHOLD, 128 * 1024);' arena1:'mallopt(M_ARENA_MAX, 1);'; do
  n=${v%%:*}; call=${v#*:}; B=$O/vcflib-fix-$n
  [ -d "$B/.git" ] || git clone -q "$SRC" "$B"
  (cd "$B" && git checkout -q b6f022c && git checkout -q -- src/vcfwave.cpp)
  # after <cstdlib>: malloc.h; before omp_set_num_threads: the mallopt call (glibc retains freed 4 MiB WFA2 segments per thread arena)
  sed -i 's|^#include <cstdlib>$|#include <cstdlib>\n#include <malloc.h>|' "$B/src/vcfwave.cpp"
  sed -i "s|^    #ifdef WFA_PARALLEL\$|    // glibc would keep each thread's freed WFA2 segments (4 MiB each): peak RSS grew with -t\n    $call\n\n    #ifdef WFA_PARALLEL|" "$B/src/vcfwave.cpp"
  (cd "$B" && git diff) > "$O/fix-$n.patch"; cat "$O/fix-$n.patch" >&2
  [ "$(grep -c '^+' "$O/fix-$n.patch")" = 5 ] || { log "unexpected patch for $n"; exit 1; }
  log "build fix-$n"; rm -f "$B/build/vcfwave"; bash "$S/11-build-vcflib.sh" b6f022c "$B" > "$O/build.fix-$n.log" 2>&1
  log "built fix-$n: md5 $(md5sum < "$B/build/vcfwave" | cut -c1-12)"
done
