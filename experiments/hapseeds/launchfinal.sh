#!/usr/bin/env bash
# Final yeast12nd rerun from one impg main commit (user, 2026-12-12): build, align, index, then 05 06 07 08 in parallel
# (each reads only the inputs, the alignments, the index and the SYNG panel, and writes its own output dir), with
# MALLOC_ARENA_MAX=8. The old steps.tsv is moved aside first, so every row comes from this commit (column 8).
# Usage: launchfinal.sh SHA   (on lambda01)
set -euxo pipefail
SHA=$1; W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/hapseeds; A=/mnt/nvme3n1/guarracino/impg-paper/yeast235/analysis/yeast12nd
export MALLOC_ARENA_MAX=8
echo "[$(date -Is)] launchfinal: impg $SHA, MALLOC_ARENA_MAX=$MALLOC_ARENA_MAX"
for f in steps.tsv scripts.tsv; do [ -e "$A/$f" ] && mv "$A/$f" "$A/$f.before-${SHA:0:7}"; done
ls -l "$A"/*.tsv.before-* >&2
bash $W/scripts/12-rerun-yeast12.sh $SHA build align index > $W/logs/final-pre.log 2>&1 && rc=0 || rc=$?
echo $rc > $W/logs/final-pre.exit; echo "[$(date -Is)] build align index exit $rc"; [ $rc = 0 ]
for s in 05 06 07 08; do
  ( bash $W/scripts/12-rerun-yeast12.sh $SHA $s > $W/logs/final-$s.log 2>&1 && rc=0 || rc=$?; echo $rc > $W/logs/final-$s.exit
    echo "[$(date -Is)] step $s exit $rc" ) &
done
wait
grep . $W/logs/final-0[5-8].exit
awk -F'\t' -v c=$SHA 'NF != 8 || $8 != c {n++} END {print NR " steps.tsv rows, " n+0 " not from " c; exit (n > 0)}' $A/steps.tsv
echo "[$(date -Is)] launchfinal: end"
