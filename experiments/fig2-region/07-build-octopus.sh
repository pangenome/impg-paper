#!/bin/bash
# octopus01 (Debian 10, cmake 3.13, no pkg-config): fetch cmake 3.31, build pkgconf, htslib and jemalloc into $DEPS, then impg at a given commit (build only).
# Usage: 07-build-octopus.sh IMPG_COMMIT LABEL   (source in $W/impg-LABEL, binary in $W/target-LABEL/release/impg)
set -euxo pipefail
S=$(cd "$(dirname "$0")" && pwd)
source $S/config.sh
COMMIT=$1
LABEL=$2
HTSLIB_VERSION=1.21
JEMALLOC_VERSION=5.3.0
CMAKE_VERSION=3.31.6
PKGCONF_VERSION=2.3.0
log "start octopus01 build: impg $COMMIT, htslib $HTSLIB_VERSION, jemalloc $JEMALLOC_VERSION, cmake $CMAKE_VERSION, pkgconf $PKGCONF_VERSION, deps $DEPS"
mkdir -p $W/deps/src
cd $W/deps/src
if [ ! -f $DEPS/lib/libhts.a ]; then
  curl -fsSL -o htslib-$HTSLIB_VERSION.tar.bz2 https://github.com/samtools/htslib/releases/download/$HTSLIB_VERSION/htslib-$HTSLIB_VERSION.tar.bz2
  tar xjf htslib-$HTSLIB_VERSION.tar.bz2
  # octopus01 has no bzlib.h and no libdeflate: build without them
  (cd htslib-$HTSLIB_VERSION && ./configure --prefix=$DEPS --disable-libcurl --disable-gcs --disable-s3 --disable-bz2 && $TS make -j $T && make install)
fi
if [ ! -f $DEPS/lib/libjemalloc.a ]; then
  curl -fsSL -o jemalloc-$JEMALLOC_VERSION.tar.bz2 https://github.com/jemalloc/jemalloc/releases/download/$JEMALLOC_VERSION/jemalloc-$JEMALLOC_VERSION.tar.bz2
  tar xjf jemalloc-$JEMALLOC_VERSION.tar.bz2
  (cd jemalloc-$JEMALLOC_VERSION && ./configure --prefix=$DEPS && $TS make -j $T && make install)
fi
# zlib-ng (CMake >= 3.14) and WFA2-lib in wfmash (CMake >= 3.16) need a newer cmake than the system 3.13.4
if [ ! -x $DEPS/cmake/bin/cmake ]; then
  curl -fsSL -o cmake-$CMAKE_VERSION.tar.gz https://github.com/Kitware/CMake/releases/download/v$CMAKE_VERSION/cmake-$CMAKE_VERSION-linux-x86_64.tar.gz
  mkdir -p $DEPS/cmake
  tar xzf cmake-$CMAKE_VERSION.tar.gz -C $DEPS/cmake --strip-components 1
fi
# WFA2-lib in wfmash calls find_package(PkgConfig REQUIRED)
if [ ! -x $DEPS/bin/pkg-config ]; then
  curl -fsSL -o pkgconf-$PKGCONF_VERSION.tar.xz https://distfiles.ariadne.space/pkgconf/pkgconf-$PKGCONF_VERSION.tar.xz
  tar xJf pkgconf-$PKGCONF_VERSION.tar.xz
  (cd pkgconf-$PKGCONF_VERSION && ./configure --prefix=$DEPS --with-system-libdir=/usr/lib/x86_64-linux-gnu --with-pkg-config-dir=/usr/lib/x86_64-linux-gnu/pkgconfig:/usr/share/pkgconfig && $TS make -j $T && make install)
  ln -s pkgconf $DEPS/bin/pkg-config
fi
export PATH=$DEPS/cmake/bin:$DEPS/bin:$PATH
cmake --version
pkg-config --version
# bindgen (hts-sys) loads the system libclang 7, which does not find its own resource headers (stddef.h)
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
ls $LIBCLANG_PATH/libclang.so /usr/lib/llvm-7/lib/clang/7.0.1/include/stddef.h
ls -la $DEPS/lib/libhts.a $DEPS/lib/libjemalloc.a
SRC=$W/impg-$LABEL
[ -d $SRC ] || git clone -q https://github.com/pangenome/impg.git $SRC
git -C $SRC fetch -q origin
git -C $SRC checkout -q --detach $COMMIT
git -C $SRC submodule update --init --recursive -q
git -C $SRC log --oneline -1
bash $S/05-impg-build-test.sh $SRC $LABEL build-only
log "end octopus01 build"
