#!/usr/bin/env bash
# Build impg commit C with PORTABLE=1 into W/bin-C/{bin,libexec/impg} on tux09 cores CORES, in its own source tree W/src-C
# (W/src stays at ff102bd for the running t1 check). Usage: buildc.sh C CORES
set -euxo pipefail
source /scratch/guarracino/tmp/impg-paper/part432/scripts/env.sh
C=$1; CORES=$2; SRC=$W/src-$C
[ -d $SRC ] || git clone -q --recursive https://github.com/pangenome/impg $SRC
git -C $SRC fetch -q origin
git -C $SRC checkout -q --detach $C
git -C $SRC submodule update --init --recursive
log "build $C start $(git -C $SRC rev-parse HEAD) cores $CORES"
(cd $SRC && taskset -c $CORES cargo build --release -j 32)
log "build $C end"
B=$W/bin-$C; rm -rf $B; mkdir -p $B/bin $B/libexec/impg
cp $SRC/target/release/impg $B/bin/
for b in ALNtoPAF FAtoGDB FastGA GIXmake GIXrm ONEview PAFtoALN wfmash gfaffix; do cp $SRC/target/release/$b $B/libexec/impg/; done
$B/bin/impg --version
touch $W/done/build.$C.ok
