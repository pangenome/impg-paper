#!/usr/bin/env bash
# Re-run experiments/graph-sharing 01-03 on yeast12 chrV with the new impg FastGA default, into $W/rerun12/sharing-SHA7.
# The graph-sharing scripts run from a copy ($S/gs-scripts) that sources the yeast235 config of 12-rerun-yeast12.sh
# (IMPG = $S/impg-SHA7), writes to $S/sharing-SHA7 and cuts the FastGA all-pairs PAF from align/yeast12nd (the new one; the
# wfmash PAF is the old one through the link) and takes impg.06graph.gfa from analysis/yeast12nd (run 12-rerun-yeast12.sh SHA 06 first).
# Usage: 13-sharing.sh SHA GRAPH_SHARING_DIR   (on lambda01, after 12-rerun-yeast12.sh SHA build align); 04-stats.sh runs here
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SHA=$1; GS=$2; S7=${SHA:0:7}; S=$W/rerun12; SC=$S/scripts-$S7; D=$S/gs-scripts
rm -rf "$D"; cp -r "$GS" "$D"
sed -i "s|^source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh|source $SC/config.sh|; s|W=\$ROOT/ci-tmp/sharing|W=$S/sharing-$S7|; s|\$ROOT/align/yeast12/|\$ROOT/align/yeast12nd/|; s|A=\$ROOT/analysis/yeast12;|A=\$ROOT/analysis/yeast12nd;|" "$D"/0[1-3]-*.sh
grep -n "^source\|W=\|align/yeast12\|analysis/yeast12" "$D"/0[1-3]-*.sh >&2
[ "$(grep -c 'A=$ROOT/analysis/yeast12nd;' "$D/01-build.sh")" = 1 ]
mkdir -p "$S/sharing-$S7"; echo "impg $SHA, MALLOC_ARENA_MAX=${MALLOC_ARENA_MAX:-unset}, $(date -Is)" > "$S/sharing-$S7/impg_commit.$S7.txt"
bash "$D/01-build.sh"
bash "$D/02-hapseeds.sh"
bash "$D/03-example.sh" 'S288C#0#chrV:480000-490000' > "$S/sharing-$S7/example.log" 2>&1
log "end 13-sharing"
