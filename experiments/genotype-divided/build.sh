#!/usr/bin/env bash
# build of contigs/$1, binary in contigs/bin/$1
set -euo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/env.sh
G=$CI/contigs; exec > $G/log/$1.build.log 2>&1; trap 'echo $? > '$G/log/$1.build.done EXIT
set -x; date; cd $G/$1; export LD_LIBRARY_PATH=target/release:$DEPS/lib
taskset -c 64-127,192-255 nice -n 10 cargo build --release -j 32
mkdir -p $G/bin/$1; cp $CI/onecmd/T4/target/release/{gfaffix,FastGA,wfmash,ALNtoPAF,FAtoGDB,GIXmake,GIXrm,ONEview,PAFtoALN} target/release/impg $G/bin/$1/; md5sum $G/bin/$1/impg; date
