#!/usr/bin/env bash
# Usage: W=... 06-pr-build.sh PR_COMMIT. Build the FASTGA fork (AndreaGuarracino/FASTGA) at head 7d8b5e0 as variant b and at the
# PR commit (branch onelib-ae38ddc: c178fc3 reverted + ae38ddc port) as variant pr. Checks that pr differs from b only in ONElib.c/.h
# and that its ONElib.c/.h md5 equal variant c of the README. src/b and bin/*.b are what 01-input.sh and 02-correct.sh expect.
set -euxo pipefail
PR=$1; W=${W:-/scratch/guarracino/tmp/impg-paper/onelib-pr}
log() { echo "[$(date '+%F %T %Z')] $*"; }
log "start 06-pr-build on $(hostname), W=$W, PR=$PR, gcc $(gcc -dumpfullversion)"
mkdir -p $W/src $W/bin
if [ ! -e /usr/include/zlib.h ]; then   # tux hosts: zlib runtime without headers, as in 00-build.sh
  Z=$HOME/.conda/pkgs/zlib-1.2.13-hd590300_5; mkdir -p $W/zdev/include $W/zdev/lib
  cp $Z/include/zlib.h $Z/include/zconf.h $W/zdev/include/; ln -sf /usr/lib/x86_64-linux-gnu/libz.so.1 $W/zdev/lib/libz.so
  export C_INCLUDE_PATH=$W/zdev/include LIBRARY_PATH=$W/zdev/lib
fi
cd $W/src
[ -d FASTGA ] || git clone -q https://github.com/AndreaGuarracino/FASTGA.git
git -C FASTGA fetch -q origin pangenome onelib-ae38ddc
for x in b:7d8b5e0 pr:$PR; do n=${x%%:*}; rm -rf $n; mkdir $n; git -C FASTGA archive ${x#*:} | tar -x -C $n; done
log "files that differ between b and pr (expected: ONElib.c ONElib.h):"
test "$(diff -rq b pr | awk '{print $2}' | xargs -n1 basename | sort | tr '\n' ' ')" = "ONElib.c ONElib.h "
md5sum b/ONElib.c b/ONElib.h pr/ONElib.c pr/ONElib.h
test "$(md5sum < pr/ONElib.c | cut -d' ' -f1)" = 69938d032a273481e4afd1a2e86d386f
test "$(md5sum < pr/ONElib.h | cut -d' ' -f1)" = 2e3cbdbc6a7c4692862a34bd5e854dcf
test "$(md5sum < b/ONElib.c | cut -d' ' -f1)" = be0605cc65bef8ac702552a5d1a8f2de
for v in b pr; do
  log "make $v"; (cd $v && make -j16 > make.log 2>&1)
  for p in FastGA PAFtoALN ALNtoPAF ONEview FAtoGDB GIXmake; do cp $v/$p $W/bin/$p.$v; done
done
md5sum $W/bin/* | tee $W/md5.txt
log "end 06-pr-build"
