#!/usr/bin/env bash
# The last missing features (wfmash graph, sv-hgsvc, part 2) once more on a faster node, beside my job above2x.rule.features. The runner writes a region when its 63 people are ready and skips the regions that are there
set -euxo pipefail
S=/moosefs/guarracino/impg-paper/genotype-above-2x/feat/graph-run/scripts; W=/scratch/guarracino/tmp/impg-paper/above2x/graph
mkdir -p "$W"; [ -x "$W/soft/bwa-mem2.avx2" ] || rsync -a "$S/../soft/" "$W/soft/"; "$W/soft/ld-linux-x86-64.so.2" --library-path "$W/soft/lib" "$W/soft/bwa-mem2.avx2" version
bash "$S/feat-graph.sh" job impgw sv-hgsvc 2 2
