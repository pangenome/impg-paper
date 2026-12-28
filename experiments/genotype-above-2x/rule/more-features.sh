#!/usr/bin/env bash
# One more worker for the wfmash features of the first phase (queue.sv of feat-graph.sh), only when the binaries run on this node
set -euxo pipefail
G=/moosefs/guarracino/impg-paper/genotype-above-2x/feat/graph-run; T=/scratch/guarracino/tmp/impg-paper/above2x/rule.check; mkdir -p "$T"; cp -r "$G/soft" "$T/"
"$T/soft/ld-linux-x86-64.so.2" --library-path "$T/soft/lib" "$T/soft/bwa-mem2.avx2" version; "$T/soft/ld-linux-x86-64.so.2" --library-path "$T/soft/lib" "$T/soft/gfainject" --help > /dev/null; test -x "$T/soft/gaf2feat"
bash "$G/scripts/feat-graph.sh" work sv
