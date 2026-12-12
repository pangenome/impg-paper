#!/usr/bin/env bash
# Draw Fig. 2-5 and Supp. Fig. S1 for the yeast12nd re-run (new impg default) without touching the paper figures.
# Usage: 15-figures.sh SHA   (the impg commit of the rerun12/scripts-SHA7 copy made by 12-rerun-yeast12.sh)
# Runs a copy of experiments/figures in $HERE/figures-run: impg depth and query use the rerun impg (scripts-SHA7/config.sh),
# rsync follows the yeast12nd links to the old wfmash alignments (-L), and the figures go to $HERE/fig-new as PDF and PNG.
set -euxo pipefail
SHA=$1
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=/mnt/nvme3n1/guarracino/impg-paper/yeast235
CFG=$ROOT/ci-tmp/hapseeds/rerun12/scripts-${SHA:0:7}/config.sh
C=$HERE/figures-run
echo "[$(date -Is)] start 15-figures: impg $SHA, config $CFG, copy $C, figures $HERE/fig-new"
ssh -n lambda01 "grep -q '^IMPG_COMMIT=$SHA' $CFG"
# every steps.tsv row must carry this impg commit in column 8 (written by timed() of the scripts-SHA7 copy), else exit 1;
# ALLOW_MIXED=1 draws previews from a steps.tsv of several commits (the count is still printed), never paper figures
[ "${ALLOW_MIXED:-0}" = 1 ] && echo "[$(date -Is)] ALLOW_MIXED=1: preview figures, steps.tsv rows of other commits are allowed" || ssh -n lambda01 "awk -F'\t' -v c=$SHA 'NF != 8 || \$8 != c {n++; if (n <= 5) print \"row \" NR \": \" \$1 \" commit \" (NF == 8 ? \$8 : \"none\") > \"/dev/stderr\"} END {print NR \" rows, \" n+0 \" not from $SHA\" > \"/dev/stderr\"; exit (n > 0 || NR == 0)}' $ROOT/analysis/yeast12nd/steps.tsv"
mkdir -p "$C" "$HERE/fig-new"
cp "$HERE"/../figures/*.py "$C/"
# the schema PDFs of Fig. 2a and 3a are found next to experiments/figures, so point the copy there
sed -i "s|os.path.dirname(os.path.abspath(__file__)), '..'|'$(cd "$HERE/.." && pwd)'|" "$C/plot_figures.py"
[ "$(grep -c "'$(cd "$HERE/.." && pwd)', 'fig[23]-schema'" "$C/plot_figures.py")" = 2 ]
sed -e "s|source \$ROOT/scripts/config.sh|source $CFG|" -e 's|^rsync -a |rsync -aL |' "$HERE/../figures/run.sh" > "$C/run.sh"
[ "$(grep -c "source $CFG" "$C/run.sh")" = 2 ] && [ "$(grep -c '^rsync -aL ' "$C/run.sh")" = 4 ]
# Fig. 3d reads graph/chrV/vcf_compare.tsv (impg chrV graph vs PGGB), which run.sh does not copy yet
sed -i "s|  --include='/graph/chrV/gfa.check.tsv' \\\\|  --include='/graph/chrV/gfa.check.tsv' --include='/graph/chrV/vcf_compare.tsv' \\\\|" "$C/run.sh"
[ "$(grep -c "include='/graph/chrV/vcf_compare.tsv'" "$C/run.sh")" = 1 ]
OUT=$HERE/fig-new bash "$C/run.sh" yeast12nd
for f in "$HERE"/fig-new/*.pdf; do pdftoppm -png -r 110 -singlefile "$f" "${f%.pdf}"; done
ls -la "$HERE"/fig-new
echo "[$(date -Is)] end 15-figures"
