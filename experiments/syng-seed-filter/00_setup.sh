#!/usr/bin/env bash
# Build impg 9f45c01 on octopus01 from a fresh clone and copy the yeast11 syng index and FASTA from lambda01.
# octopus01 has cmake 3.13.4, WFA2-lib needs >= 3.16: copy the deps prefix (cmake 3.31, htslib, jemalloc, pkgconf)
# from /tmp/impg-paper/wfmash-det/deps/prefix, the same recipe as experiments/fig2-region/07-build-octopus.sh.
set -euxo pipefail
W=/tmp/impg-paper/seedfilter
COMMIT=9f45c0107631af2c868e6e6a8ea1250e522dad0d
SRC=$W/impg-9f45c01
DEPS=$W/deps/prefix
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
mkdir -p $W/data $W/deps
log "deps copy start"
[ -f $DEPS/lib/libhts.a ] || cp -a /tmp/impg-paper/wfmash-det/deps/prefix $DEPS
export PATH=$DEPS/cmake/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib"
export XDG_CACHE_HOME=$W/xdg-cache
mkdir -p $XDG_CACHE_HOME
[ -d $SRC ] || git clone --recursive https://github.com/pangenome/impg $SRC
git -C $SRC checkout -q --detach $COMMIT
git -C $SRC submodule update --init --recursive
test "$(git -C $SRC rev-parse HEAD)" = "$COMMIT"
cmake --version; rustc --version; cargo --version
log "build start"
cd $SRC
rm -rf $SRC/target/release/build/wfmash-rs-*
cargo build --release -j 32
$SRC/target/release/impg --version
log "build end"
log "copy start"
rsync -a lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/syng/yeast11/yeast11.syng.* $W/data/
rsync -a lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/input/yeast11.fa lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/input/yeast11.fa.fai $W/data/
ssh lambda01 'cd /mnt/nvme3n1/guarracino/impg-paper/yeast235 && md5sum syng/yeast11/yeast11.syng.* input/yeast11.fa' | sed 's#[^ ]*/##' > $W/data/lambda01.md5
(cd $W/data && md5sum yeast11.syng.* yeast11.fa) > $W/data/octopus01.md5
diff <(awk '{print $1, $2}' $W/data/lambda01.md5 | sort -k2) <(awk '{print $1, $2}' $W/data/octopus01.md5 | sort -k2)
ls -la $W/data
log "copy end"
touch $W/setup.done
