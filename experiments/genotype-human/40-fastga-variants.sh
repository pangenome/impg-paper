#!/usr/bin/env bash
# Why does the FastGA graph path (graph.fair, 3,083 QVs > 33) lose haplotypes against wfmash (graph.wfmash, 3,108)? (user 2026-12-18)
# impg fa5e9760 default FastGA: FastGA -H -f2 (seeds unique per haplotype), then sweepga's filter: num-mappings 1:1 (auto with FastGA),
# plane sweep overlap 0.95, scaffolds jump 50k mass 10k many:many; seqwish --min-match-len 23. graph.wfmash used --no-filter and 2:2.
# One factor per variant (32-fair.sh impgf*): impgfn --no-filter, impgf22 --num-mappings 2:2, impgfk --min-match-len 101,
# impgff4 --fastga-frequency 4, impgfnk --no-filter --min-match-len 101, impgfm1k --min-map-length 1k (drops the short reverse and off-diagonal repeat hits, case regions below).
# Runs on a tux node like the wfmash variants: local /scratch copy (tux-local.sh), cores 24-39,72-87, 4 jobs x 8 threads.
# Usage (on the tux node): 40-fastga-variants.sh TOOL   -> fair/TOOL, fair/logs/TOOL.HOST.log and .done (exit code)
set -euxo pipefail
L=/scratch/guarracino/tmp/impg-paper/fair-tux; T=$1; H=$(hostname -s)
cd $L; rc=0
FAIR_TUX=$L bash scripts/32-fair.sh run "$T" 24-39,72-87 > fair/logs/$T.$H.log 2>&1 || rc=$?
echo $rc > fair/logs/$T.$H.done
