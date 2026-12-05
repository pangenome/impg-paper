# Shared settings for every step. Edit only here.
IMPG_REPO=https://github.com/pangenome/impg.git
IMPG_COMMIT=3e984eb9af7bf47e7e4df50aa3d383b16541296c   # main, 2026-12-05 (FastGA Local_Alignment band clip, #351)
YEAST_FA=/mnt/nvme3n1/erikg/sxgc-yeast/syng/yeast.fa   # 235 SAMPLE#HAP haplotypes, 3,336,976,858 bp
ROOT=/mnt/nvme3n1/guarracino/impg-paper/yeast235       # work directory on lambda01
THREADS=32   # FastGA GIXmake refuses more than 32 threads ("# of threads can be at most 32")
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
CIGZIP_REPO=https://github.com/AndreaGuarracino/cigzip.git
CIGZIP_COMMIT=12e3c3703e1ed1e9f16dc99fb5319ca15ce52916   # main
CIGZIP=$ROOT/cigzip/target/release/cigzip
