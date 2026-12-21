#!/usr/bin/env bash
# Build vcfwave at the commits around the record-parallel driver (fb0c96d) with 11-build-vcflib.sh (same toolchain and libs as the
# Fig. 3d b6f022c build): b118a9b (guix version, and parent of fb0c96d), fb0c96d, 44eb974 (child of fb0c96d, vcffixup only), b6f022c. Clones from the existing b6f022c clone.
# Commits before 8ffeb63 call pybind11_add_module unconditionally: pybind11 2.10.4 and python 3.11.14 from the store via the
# CMAKE_PREFIX_PATH environment variable (cmake reads it besides -DCMAKE_PREFIX_PATH) and PATH.
# Usage: 01-build.sh SCRIPTS OUT [COMMITS]   (on octopus05; SCRIPTS = a copy of experiments/indel-concordance)
set -euxo pipefail
export TZ=CET-1   # the laptop zone (CET, UTC+1)
S=$1; O=$2; SRC=/moosefs/guarracino/tmp/impg-paper/vcflib-ab/vcflib-b6f022c
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14; export CMAKE_PREFIX_PATH=/gnu/store/0z9bxdg9z8mz5jdg1d40xkkc2dzz7g13-pybind11-2.10.4:$PY PATH=$PY/bin:$PATH
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
for c in ${3:-b118a9b 44eb974 fb0c96d b6f022c}; do
  [ -d "$O/vcflib-$c/.git" ] || git clone -q "$SRC" "$O/vcflib-$c"
  (cd "$O/vcflib-$c" && git remote set-url origin https://github.com/vcflib/vcflib.git)
  log "build $c"; bash "$S/11-build-vcflib.sh" $c "$O/vcflib-$c" > "$O/build.$c.log" 2>&1
  log "built $c: md5 $(md5sum < "$O/vcflib-$c/build/vcfwave" | cut -c1-12)"
done
