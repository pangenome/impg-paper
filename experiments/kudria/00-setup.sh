#!/usr/bin/env bash
# On octopus01: split yeast11 into S288C#0 (query) and one FASTA per target haplotype (3 S. kudriavzevii + CBS432#0 control),
# copy the 129-tile windows, and build the sweepga CLI at the commit impg 2c123bf pins (c512e41), to filter raw PAFs on/off.
set -euxo pipefail
W=/tmp/impg-paper/kudria
SRCW=/tmp/impg-paper/sweepga-filter/input
DEPS=/tmp/impg-paper/impg-2c123bf/deps/prefix
REV=c512e41adabce366cdfa3073aa1c6c840081a727
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
mkdir -p $W/fa $W/logs $W/tmp
cp $SRCW/windows.tsv $W/windows.tsv
md5sum $SRCW/yeast11.fa $W/windows.tsv
for h in S288C CR85 IFO1802 ZP591 CBS432; do
  awk -v p=">$h#0#" '/^>/{k=index($0,p)==1} k' $SRCW/yeast11.fa > $W/fa/$h.fa
  log "$h: $(grep -c '>' $W/fa/$h.fa) sequences, $(grep -v '>' $W/fa/$h.fa | tr -d '\n' | wc -c) bp"
done
SRC=$W/sweepga-c512e41
export PATH=$DEPS/cmake/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib" LD_LIBRARY_PATH=$DEPS/lib
export XDG_CACHE_HOME=$W/xdg-cache-sweepga PORTABLE=1 CARGO_TARGET_DIR=$SRC/target
mkdir -p $XDG_CACHE_HOME
[ -d $SRC ] || git clone https://github.com/pangenome/sweepga $SRC
git -C $SRC checkout -q --detach $REV
git -C $SRC submodule update --init --recursive
log "sweepga build start $(git -C $SRC rev-parse HEAD)"
(cd $SRC && cargo build --release --locked -j 32 --bin sweepga)
$SRC/target/release/sweepga --version
touch $W/setup.done
log done
