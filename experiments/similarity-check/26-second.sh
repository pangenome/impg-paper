#!/usr/bin/env bash
# A second count of every pair with WFA2-lib (second.cpp), another exact aligner with the same scores: how much depends on the best alignment that an aligner picks.
# Usage: 26-second.sh build (octopus01, which has a compiler); 26-second.sh run THREADS (octopus02, 2 hours on 24 threads); 26-second.sh table
set -euxo pipefail
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
S=$W/src/WFA2-lib; O=$L/second
case $1 in
build)
  [ -e $S/Makefile ] || { git clone -q https://github.com/smarco/WFA2-lib $S; git -C $S checkout -q add8f266ff14940c4e1449faf695577760c19c5b; }
  mkdir -p $S/build $S/lib; [ -e $S/lib/libwfa.a ] || make -s -C $S all CC=/usr/bin/gcc CPP=/usr/bin/g++ BUILD_TOOLS=0 BUILD_EXAMPLES=0 BUILD_CPP=0
  /usr/bin/g++ -O3 -mavx2 -std=c++14 -fopenmp -I$S $W/scripts/second.cpp $S/lib/libwfa.a -lm -o $W/bin/second; $W/bin/second --test | tee $W/tables/second-test.tsv;;
run) mkdir -p $O; timed second $W/bin/second $2 $O/rev < $W/pairs/list.tsv 2> $W/logs/second.log;;
table) timed second_table $PY $W/scripts/26-second.py $W $L;;
esac
