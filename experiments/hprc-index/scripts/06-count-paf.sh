#!/usr/bin/env bash
# Count records (lines) in each of the 466 merged HPRC r2 PAF files, 16 in parallel (octopus01). Output OUT/paf_records.tsv
set -euxo pipefail
OUT=/moosefs/guarracino/tmp/impg-paper/hprc-index
ls /moosefs/guarracino/tracepoints/hprcv2-25k-pafs/*.merged.paf.gz > $OUT/paf.list
echo "[$(date '+%F %T %Z')] start, files $(wc -l < $OUT/paf.list)"
xargs -P 16 -I{} sh -c 'set -e; n=$(zcat {} | wc -l); printf "%s\t%s\n" "$(basename {})" "$n"' < $OUT/paf.list > $OUT/paf_records.tsv
echo "[$(date '+%F %T %Z')] end, rows $(wc -l < $OUT/paf_records.tsv), records $(awk '{s+=$2} END{print s}' $OUT/paf_records.tsv)"
