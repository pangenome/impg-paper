#!/usr/bin/env bash
# Draw Fig. 3 with the new Fig. 3d table: a copy of the a39d01a figure tables (experiments/hapseeds/figures-run/data/yeast12nd,
# filled by hapseeds/15-figures.sh) with graph/chrV/strict/strict.tsv replaced by results/strict.tsv of run.sh.
# Usage: plot.sh   (on the laptop: plotting only). Output: fig/fig3-graph.pdf and .png, results/plot.log
set -euxo pipefail
H=$(cd "$(dirname "$0")" && pwd); E=$(cd "$H/.." && pwd)
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
cp -r "$E/hapseeds/figures-run/data/yeast12nd" "$T/"
cp "$H/results/strict.tsv" "$T/yeast12nd/graph/chrV/strict/strict.tsv"
mkdir -p "$H/fig" "$T/fig"
python3 "$E/figures/plot_figures.py" "$T/yeast12nd" "$T/fig" 2> "$H/results/plot.log"
grep 'Fig. 3d' "$H/results/plot.log"
cp "$T/fig/fig3-graph.pdf" "$H/fig/"   # only Fig. 3 changes; the other figures are those of hapseeds/fig-new
pdftoppm -png -r 200 -singlefile "$H/fig/fig3-graph.pdf" "$H/fig/fig3-graph"
