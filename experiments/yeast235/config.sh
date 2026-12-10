# Shared settings for every step. Edit only here.
IMPG_REPO=https://github.com/pangenome/impg.git
IMPG_COMMIT=ea6c6e261278064342360a3dab4a5488bf74624e   # main, 2026-12-09 (index tree order #392, FastGA haplotype seeds #391)
YEAST_FA=/mnt/nvme3n1/erikg/sxgc-yeast/syng/yeast.fa   # 235 SAMPLE#HAP haplotypes, 3,336,976,858 bp
ROOT=/mnt/nvme3n1/guarracino/impg-paper/yeast235       # work directory on lambda01
THREADS=32   # FastGA GIXmake refuses more than 32 threads ("# of threads can be at most 32")
SYNG_MAX_CHAIN_GAP=30000   # every impg query on a syng index passes --syng-max-chain-gap $SYNG_MAX_CHAIN_GAP (user 2026-12-09; experiments/syng-chain-gap, yeast11-cer sweep)
IMPG_DIR=$ROOT/impg-${IMPG_COMMIT:0:7}   # one checkout per commit, so a rebuild never replaces a running binary
IMPG=$IMPG_DIR/target/release/impg
log() { echo "[$(date -Is)] $*" >&2; }
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export PATH=$HOME/.cargo/bin:$PATH
# C libraries built by 00-build.sh into $DEPS, found at build time through these
# variables and at run time through the rpath.
HTSLIB_VERSION=1.21
JEMALLOC_VERSION=5.3.0
DEPS=$ROOT/deps/prefix
export CPATH=$DEPS/include${CPATH:+:$CPATH}
export LIBRARY_PATH=$DEPS/lib${LIBRARY_PATH:+:$LIBRARY_PATH}
export PKG_CONFIG_PATH=$DEPS/lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}
export CFLAGS="-I$DEPS/include ${CFLAGS:-}" CXXFLAGS="-I$DEPS/include ${CXXFLAGS:-}" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib ${LDFLAGS:-}"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib ${RUSTFLAGS:-}"
