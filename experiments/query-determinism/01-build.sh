#!/usr/bin/env bash
# lambda01: impg 9d150ec binaries. bin-main = the build used by genotype-human/89-rerun464.sh (LB, md5 9581a200);
# bin-dump = 9d150ec + stage-dump.patch (prototype only, never pushed): with IMPG_STAGE_DUMP=DIR it writes the GFA after each graph stage.
set -euxo pipefail
LB=/mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-9d150ec; W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/query-determinism
C=9d150eceb12466aadcfa43a4e135ab757fd69c43; S=$(cd "$(dirname "$0")" && pwd); SRC=$W/impg-dump
DEPS=/mnt/nvme3n1/guarracino/impg-paper/yeast235/deps/prefix
export PATH=$HOME/.cargo/bin:$DEPS/bin:$PATH CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
log() { echo "[$(date -Is)] $*" >&2; }
[ "$(git -C $LB rev-parse HEAD)" = $C ]; mkdir -p $W
BINS="impg gfaffix wfmash FastGA FAtoGDB GIXmake GIXrm ONEview ALNtoPAF PAFtoALN"
mkdir -p $W/bin-main; for b in $BINS; do cp $LB/target/release/$b $W/bin-main/; done
log "bin-main: impg $C md5 $(md5sum < $W/bin-main/impg | cut -c1-8)"
[ -d $SRC ] || git clone -q $LB $SRC
git -C $SRC checkout -q -f --detach $C; git -C $SRC submodule update --init --recursive
git -C $SRC apply $S/stage-dump.patch
[ -d $W/target-dump ] || cp -a $LB/target $W/target-dump
log "build start bin-dump"; mkdir -p $W/tmp; (cd $SRC; TMPDIR=$W/tmp CARGO_TARGET_DIR=$W/target-dump taskset -c 64-127 cargo build --release -j 32)
mkdir -p $W/bin-dump; for b in $BINS; do cp $W/target-dump/release/$b $W/bin-dump/; done
log "build end bin-dump: impg md5 $(md5sum < $W/bin-dump/impg | cut -c1-8), diff $(git -C $SRC diff --stat | tail -1)"
