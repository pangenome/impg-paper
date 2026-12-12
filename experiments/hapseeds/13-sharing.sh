#!/usr/bin/env bash
# Re-run experiments/graph-sharing 01-03 on yeast12 chrV with the new impg FastGA default, into $W/rerun12/sharing.
# The graph-sharing scripts run from a copy ($S/gs-scripts) that sources the yeast235 config of 12-rerun-yeast12.sh
# (IMPG = $S/impg-SHA7), writes to $S/sharing and cuts the FastGA all-pairs PAF from align/yeast12nd (the new one; the
# wfmash PAF is the old one through the link). impg.06graph.gfa is still the old 06-graph chrV graph (06 waits for #417).
# Usage: 13-sharing.sh SHA GRAPH_SHARING_DIR   (on lambda01, after 12-rerun-yeast12.sh SHA build align); 04-stats.sh runs here
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SHA=$1; GS=$2; S7=${SHA:0:7}; S=$W/rerun12; SC=$S/scripts-$S7; D=$S/gs-scripts
rm -rf "$D"; cp -r "$GS" "$D"
sed -i "s|^source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh|source $SC/config.sh|; s|W=\$ROOT/ci-tmp/sharing|W=$S/sharing|; s|\$ROOT/align/yeast12/|\$ROOT/align/yeast12nd/|" "$D"/0[1-3]-*.sh
grep -n "^source\|W=\|align/yeast12" "$D"/0[1-3]-*.sh >&2
mkdir -p "$S/sharing"; echo "impg $SHA, $(date -Is)" > "$S/sharing/impg_commit.$S7.txt"
bash "$D/01-build.sh"
bash "$D/02-hapseeds.sh"
bash "$D/03-example.sh" 'S288C#0#chrV:480000-490000' > "$S/sharing/example.log" 2>&1
log "end 13-sharing"
