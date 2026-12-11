#!/usr/bin/env bash
# Copy the small tables of one yeast235 subset from lambda01 into data/SUB/ and draw Fig. 2-5 and Supp. Fig. S1.
# Usage: run.sh SUB   (yeast12 now; scrap135-outgroups for the paper run)
# GFA, PAF and FASTA stay on lambda01: only the region graphs are binned there (gfa_bins.py) and the bins copied.
set -euxo pipefail
SUB=$1
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=/mnt/nvme3n1/guarracino/impg-paper/yeast235
A=$ROOT/analysis/$SUB
D=$HERE/data/$SUB
OUT=$(cd "$HERE/../../drafts/bioinformatics-2027-01/fig" && pwd)
REGION_INPUT=fastga.none.paf   # must match REGION_INPUT in plot_figures.py
FIG5_INPUT=fastga.none.paf     # must match FIG5_INPUT in plot_figures.py
NBINS=200
GRAPH_INPUT=wfmash.giant_0.99.paf   # laced graph of Fig. 3d, must match GRAPH_INPUT in plot_figures.py
INTRO_SETS="fastga.none.paf wfmash.none.paf wfmash.giant_0.99.paf"   # must match INTRO_SETS in plot_figures.py
INTRO_CONTIGS='AIS#2#chrVI AIS#2#chrVII AIS#1#chrIV'                 # must match INTROGRESSION in plot_figures.py
echo "[$(date -Is)] start run.sh: subset $SUB, lambda01:$A -> $D, figures -> $OUT"
mkdir -p "$D/input" "$D/align" "$D/syng"
rsync -a --prune-empty-dirs --include='*/' \
  --include='/steps.tsv' --include='/scripts.tsv' \
  --include='/region/*.tsv' --include='/region/*.bed' \
  --include="/region/$REGION_INPUT/*.similarity.tsv" --include="/region/$REGION_INPUT/*.pca.tsv" \
  --include="/region/$REGION_INPUT/*.refine.tsv" --include="/region/$REGION_INPUT/*.refine.support.bed" \
  --include='/graph/*/partition.stats.tsv' --include='/graph/*/partitions.bed' --include='/graph/*/laced.check.tsv' \
  --include='/graph/chrV/gfa.check.tsv' \
  --include='/genotype/score/summary.tsv' --include='/genotype/score/windows.tsv' \
  --include='/genotype/*.mosaic.tsv' --include='/genotype/*.readstats.tsv' \
  --include="/fig5/$FIG5_INPUT/depth.depth*.bed" --include="/fig5/$FIG5_INPUT/depth.summary.txt" \
  --include="/fig5/$FIG5_INPUT/phr.tsv" --include='/fig5/introgression/positive_control.tsv' --include='/fig5/introgression/segments.*.tsv' \
  --exclude='*' "lambda01:$A/" "$D/"
rsync -a "lambda01:$ROOT/input/$SUB.species.tsv" "lambda01:$ROOT/input/$SUB.fa.fai" "$D/input/"
rsync -a --prune-empty-dirs --include='*/' --include='align.summary.tsv' --exclude='*' "lambda01:$ROOT/align/$SUB/" "$D/align/"
rsync -a "lambda01:$ROOT/syng/$SUB-cer/prof/syng.summary.tsv" "$D/syng/"
cut -f4 "$D/region/candidates.bed" | while read -r name; do
  ssh lambda01 python3 -I - "$A/region/$REGION_INPUT/$name.gfa" "$NBINS" < "$HERE/gfa_bins.py" > "$D/region/$REGION_INPUT/$name.gfa.bins.tsv"
  echo "[$(date -Is)] $name: $(($(wc -l < "$D/region/$REGION_INPUT/$name.gfa.bins.tsv") - 1)) bin rows"
done
# Fig. 3d: node sharing along S288C chrV and private bp per haplotype, in the chrV graphs (impg, PGGB) and the laced graph
mkdir -p "$D/graph/var"
PGFA=$(ssh lambda01 "ls $A/graph/chrV/pggb/*.smooth.final.gfa")
for g in "impg:$A/graph/chrV/impg.gfa" "pggb:$PGFA" "laced:$A/graph/$GRAPH_INPUT/laced.gfa"; do
  for t in windows haplotypes; do
    ssh lambda01 "python3 -I - $t ${g%%:*} ${g#*:} 'S288C#0#chrV' 100000 '#chrV(_[0-9]+)?\$'" < "$HERE/graph_var.py" > "$D/graph/var/${g%%:*}.$t.tsv"
  done
done
# Fig. 5d: best homolog (nth.best 1) of every 1 kb window of the introgression control contigs
mkdir -p "$D/fig5/introgression/best"
for s in $INTRO_SETS; do
  for c in $INTRO_CONTIGS; do
    q=$(echo "$c" | cut -d'#' -f1,2 | tr '#' '-')
    ssh lambda01 "awk -F'\t' -v c='$c' '\$1 == c && \$10 == 1' $A/fig5/$s/untangle/$q.bedpe" | cut -f1-7 > "$D/fig5/introgression/best/$s.$q.$(echo "$c" | cut -d'#' -f3).tsv"
  done
done
wc -l "$D"/graph/var/*.tsv "$D"/fig5/introgression/best/*.tsv
echo "[$(date -Is)] copied $(find "$D" -type f | wc -l) files, $(du -sh "$D" | cut -f1)"
python3 "$HERE/plot_figures.py" "$D" "$OUT"
echo "[$(date -Is)] end run.sh"
