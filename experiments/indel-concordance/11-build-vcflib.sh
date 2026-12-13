#!/usr/bin/env bash
# Build vcfwave of vcflib COMMIT on octopus02 without a guix daemon: guix gcc-toolchain 13.3.0 (shims add host kernel
# headers), cmake and pkg-config from the store, and the same htslib 1.21, tabixpp 1.1.2 and WFA2-lib 2.3.6 that the
# guix vcflib-1.0.15-1.b118a9b vcfwave links; libvcflib static (dynamic libvcflib needs pybind11 for pyvcflib). Usage: 11-build-vcflib.sh COMMIT OUTDIR
set -euxo pipefail
export TZ=MST7
C=$1; O=$2; S=/gnu/store
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
TC=$S/10krix03rl5hqjv2c0qmj44ic9bgd8rc-gcc-toolchain-13.3.0
HTS=$S/jz7366rrf71psfwn8rlw93kgajn7a7bl-htslib-1.21; TBX=$S/x5c5gzqrds29vrq1f42ypnkafjknxmd0-tabixpp-1.1.2
WFA=$S/4m1gya03nrf9yygga3hkwqvba0x5ir7q-wfa2-lib-2.3.6; Z=$S/2jzflb96n50lknzn7znfq9ri4qlbifjc-zlib-1.3.1
BZ=$S/wxk8wshh659h3v1hy5rfvrh32z9qc7aa-bzip2-1.0.8; XZ=$S/y2j4x7x177cg0s1s6q7r7s7b2rsjh1gq-xz-5.4.5
CMAKE=$S/znzjvzcmq5z6wzz9mdbqk9kiwc53vzbm-cmake-minimal-3.31.10/bin/cmake; PKG=$S/2862nsy960k83ci9k4jdmvwp100q07gs-pkg-config-0.29.2/bin
log "start 11-build-vcflib: commit $C, output $O, toolchain $TC, htslib $HTS, tabixpp $TBX, WFA2 $WFA"
[ -d "$O/.git" ] || git clone -q --recursive https://github.com/vcflib/vcflib.git "$O"
cd "$O"; git checkout -q "$C"; git submodule update --init --recursive -q
log "vcflib $(git log -1 --format='%H %cd')"
mkdir -p shim
for t in gcc g++; do printf '#!/bin/sh\nexec %s/bin/%s -B%s/bin/ -idirafter /usr/include -idirafter /usr/include/x86_64-linux-gnu "$@"\n' $TC $t $TC > shim/$t; chmod +x shim/$t; done
export PATH=$PKG:$TC/bin:$PATH PKG_CONFIG_PATH=$HTS/lib/pkgconfig:$TBX/lib/pkgconfig:$WFA/lib/pkgconfig:$Z/lib/pkgconfig:$XZ/lib/pkgconfig
export LIBRARY_PATH=$TC/lib:$HTS/lib:$TBX/lib:$WFA/lib:$Z/lib:$BZ/lib:$XZ/lib
"$CMAKE" -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_DOC=OFF -DZIG=OFF -DBUILD_STATIC_LIBS=ON -DCMAKE_C_COMPILER=$PWD/shim/gcc -DCMAKE_CXX_COMPILER=$PWD/shim/g++ \
  -DCMAKE_PREFIX_PATH="$HTS;$TBX;$WFA;$Z;$BZ;$XZ" -DCMAKE_INSTALL_RPATH="$HTS/lib;$TBX/lib;$WFA/lib;$Z/lib;$BZ/lib;$XZ/lib;$PWD/build" \
  -DCMAKE_BUILD_WITH_INSTALL_RPATH=ON > build.cmake.log 2>&1
"$CMAKE" --build build -j 32 --target vcfwave > build.make.log 2>&1
ldd build/vcfwave | tee build.ldd.txt
! grep -q 'not found' build.ldd.txt
build/vcfwave -h 2>&1 | head -20
log "end 11-build-vcflib: $O/build/vcfwave"
