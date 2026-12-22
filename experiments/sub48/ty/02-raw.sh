#!/usr/bin/env bash
# octopus10: unfiltered FastGA alignments of sub48 with the current impg default seeds (impg e6a5f90, --no-filter), to see how much Ty sequence the filter removes.
set -euxo pipefail
W=/scratch/guarracino/tmp/impg-paper/ty48; H=/moosefs/guarracino/tools/impg-main-e6a5f90; mkdir -p $W/tmp; cd $W
export PATH=$H:$PATH LD_LIBRARY_PATH=/moosefs/guarracino/tmp/impg-paper/paper-placeholders/deps-lib XDG_CACHE_HOME=$W/xdg
echo "[$(date '+%F %T %Z')] start $(cat $H/BUILD.txt)"
cp /moosefs/guarracino/tmp/impg-paper/sub48-y3/input/sub48.fa* .
rc=0; impg align --sequence-files sub48.fa --format paf --aligner fastga --sparsify none --no-filter -o raw --temp-dir $W/tmp -t 20 -v 2 || rc=$?
echo "[$(date '+%F %T %Z')] end"; echo "exit $rc" > raw.done
