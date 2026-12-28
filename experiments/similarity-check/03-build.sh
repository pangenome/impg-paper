#!/usr/bin/env bash
# Builds pairs.cpp with edlib v1.2.7 and ksw2 289609b on octopus01 (the node has no compiler) and tests it on 2,000 random pairs.
set -euxo pipefail
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
K=$W/src/ksw2; E=$W/src/edlib/edlib; mkdir -p $K $W/src/edlib $W/pairs $W/bin $W/tables; cd $W/src
[ -e $K/ksw2.h ] || curl -fsSL https://github.com/lh3/ksw2/archive/289609bd9e5381a13b16239d0a7703f1ff03f9ca.tar.gz | tar xz -C $K --strip-components 1
[ -e $E/src/edlib.cpp ] || curl -fsSL https://github.com/Martinsos/edlib/archive/refs/tags/v1.2.7.tar.gz | tar xz -C $W/src/edlib --strip-components 1
/usr/bin/gcc -O3 -msse4.1 -c $K/ksw2_extd2_sse.c -I$K -o ksw2_extd2_sse.o
/usr/bin/g++ -O3 -fopenmp -std=c++14 -I$K -I$E/include $W/scripts/pairs.cpp $E/src/edlib.cpp ksw2_extd2_sse.o -o $W/bin/pairs
$W/bin/pairs --test | tee $W/tables/pairs-test.tsv
