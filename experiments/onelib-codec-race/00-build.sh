#!/usr/bin/env bash
# Build the three FastGA variants and the reproducer binaries in $W (default /scratch/guarracino/tmp/impg-paper/onelib-race).
# The variants share the FASTGA fork tree 7d8b5e0 (branch pangenome) and differ only in ONElib.c/ONElib.h:
#   a = racy: ONElib of fork bd3d794 (= the parent of our fix c178fc3; FASTGA upstream ONElib + TMPDIR patch)
#   b = ours: fork 7d8b5e0 as is (our fix c178fc3 = ONEcode PR #7)
#   c = Richard: a + git diff b06bbf5 ae38ddc -- ONElib.c ONElib.h of ONEcode, ported (ae38ddc-on-fastga-bd3d794.patch)
# ThreadSanitizer binaries are built on octopus01 by 03b-tsan.sh (gcc 12 TSan does not start on the tux hosts).
# Reproducer (repro.c from the PR #7 body) against ONEcode's own ONElib at b06bbf5 (racy), d4aa3e4 (PR #7 head), ae38ddc.
set -euxo pipefail
E=$(cd "$(dirname "$0")" && pwd)
W=${W:-/scratch/guarracino/tmp/impg-paper/onelib-race}
log() { echo "[$(date '+%F %T %Z')] $*"; }
log "start 00-build on $(hostname), W=$W, gcc $(gcc -dumpfullversion)"
mkdir -p $W/src $W/bin
# tux hosts have the zlib 1.2.13 runtime but no headers: use the headers of the same zlib version from a conda package
# and link against the system /usr/lib/x86_64-linux-gnu/libz.so.1
if [ ! -e /usr/include/zlib.h ]; then
  Z=$HOME/.conda/pkgs/zlib-1.2.13-hd590300_5
  mkdir -p $W/zdev/include $W/zdev/lib
  cp $Z/include/zlib.h $Z/include/zconf.h $W/zdev/include/
  ln -sf /usr/lib/x86_64-linux-gnu/libz.so.1 $W/zdev/lib/libz.so
  export C_INCLUDE_PATH=$W/zdev/include LIBRARY_PATH=$W/zdev/lib
  log "zlib headers from $Z, library $(readlink -f $W/zdev/lib/libz.so)"
fi
cd $W/src
[ -d FASTGA ] || git clone -q https://github.com/AndreaGuarracino/FASTGA.git
[ -d ONEcode ] || git clone -q https://github.com/thegenemyers/ONEcode.git
git -C ONEcode fetch -q origin pull/7/head:pr7 || git -C ONEcode rev-parse --verify pr7
git -C FASTGA fetch -q origin
for v in a b c; do rm -rf $v; mkdir $v; git -C FASTGA archive 7d8b5e0 | tar -x -C $v; done
git -C FASTGA show bd3d794:ONElib.c > a/ONElib.c
git -C FASTGA show bd3d794:ONElib.h > a/ONElib.h
cp a/ONElib.c c/ONElib.c; cp a/ONElib.h c/ONElib.h
(cd c && patch -p1 < $E/ae38ddc-on-fastga-bd3d794.patch)
# check: c's code changes equal ONEcode's b06bbf5..ae38ddc changes, except comment headers and the int len of FASTGA's older vcAddToTable
diff <(diff a/ONElib.c c/ONElib.c | grep '^[<>]' | grep -v 'Last edited' | sed 's/int len/I64 len/') \
     <(diff <(git -C ONEcode show b06bbf5:ONElib.c) <(git -C ONEcode show ae38ddc:ONElib.c) | grep '^[<>]' | grep -v 'Last edited\|May 14 16:34' | sed 's/  I64 i;$/  int i;/')
diff <(diff a/ONElib.h c/ONElib.h | grep '^[<>]' | grep -v 'Last edited') <(diff <(git -C ONEcode show b06bbf5:ONElib.h) <(git -C ONEcode show ae38ddc:ONElib.h) | grep '^[<>]' | grep -v 'Last edited')
log "variant trees differ only in ONElib.c/.h:"
for v in b c; do diff -rq a $v || true; done
for v in a b c; do
  log "make variant $v"
  (cd $v && make -j16 > make.log 2>&1)
  for p in FastGA PAFtoALN ALNtoPAF ONEview FAtoGDB GIXmake; do cp $v/$p $W/bin/$p.$v; done
  (cd $v && gcc -O1 -g -fsanitize=address -fno-omit-frame-pointer -fno-strict-aliasing -o $W/bin/PAFtoALN.asan.$v PAFtoALN.c GDB.c alncode.c hash.c gene_core.c ONElib.c -lpthread -lm -lz)
done
# reproducer: o1 = ONEcode b06bbf5, o2 = PR #7 head d4aa3e4, o3 = ae38ddc
for x in o1:b06bbf5 o2:d4aa3e4 o3:ae38ddc; do n=${x%%:*}; r=${x#*:}
  rm -rf $n; mkdir $n; git -C ONEcode show $r:ONElib.c > $n/ONElib.c; git -C ONEcode show $r:ONElib.h > $n/ONElib.h; cp $E/repro.c $n/
  (cd $n && gcc -O3 repro.c ONElib.c -lpthread -lz -lm -o $W/bin/repro.$n \
         && gcc -O3 -DNTHREADS=32 -DNLINES=500000 repro.c ONElib.c -lpthread -lz -lm -o $W/bin/repro32.$n \
         && gcc -O3 -DNTHREADS=32 -DNLINES=5000000 repro.c ONElib.c -lpthread -lz -lm -o $W/bin/repro32L.$n \
         && gcc -O1 -g -fsanitize=address -fno-omit-frame-pointer repro.c ONElib.c -lpthread -lz -lm -o $W/bin/repro.asan.$n)
done
log "md5 of ONElib sources and binaries"
( for v in a b c o1 o2 o3; do md5sum $v/ONElib.c $v/ONElib.h; done; md5sum $W/bin/* ) | tee $W/md5.txt
log "end 00-build"
