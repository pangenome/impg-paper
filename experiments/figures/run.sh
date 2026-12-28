#!/usr/bin/env bash
# Copy the small tables of one yeast235 subset from lambda01 into data/SUB/ and draw Fig. 2-5 and Supp. Fig. S1.
# Usage: run.sh SUB   (yeast12 now; scrap135-outgroups for the paper run)
# plot_figures.py draws Fig. 5 from data/sub48/ (made by run-sub48.sh), so it does not draw the Fig. 5 tables made here.
# GFA, PAF and FASTA stay on lambda01: only the region graphs are binned there (gfa_bins.py) and the bins copied.
# Not for yeast12nd: data/yeast12nd/region and graph are newer (impg 71b79f3, -d 25k, experiments/fig3-impg-main/README.md) than lambda01:analysis/yeast12nd.
set -euxo pipefail
SUB=$1
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=/mnt/nvme3n1/guarracino/impg-paper/yeast235
A=$ROOT/analysis/$SUB
D=$HERE/data/$SUB
OUT=${OUT:-$(cd "$HERE/../../drafts/bioinformatics-2027-01/fig" && pwd)}   # set OUT to preview elsewhere
REGION_INPUT=fastga.none.paf   # must match REGION_INPUT in plot_figures.py
FIG5_INPUT=fastga.none.paf     # not drawn
NBINS=200
GRAPH_INPUT=wfmash.giant_0.99.paf   # laced graph of Fig. 3d, must match GRAPH_INPUT in plot_figures.py
INTRO_SETS="fastga.none.paf wfmash.none.paf wfmash.giant_0.99.paf"   # not drawn
INTRO_CONTIGS='AIS#2#chrVI AIS#2#chrVII AIS#1#chrIV'                 # not drawn
REF=S288C#0         # reference haplotype, must match REF in plot_figures.py
FIG5_REFS="S288C#0 CBS432#0 IFO1802#0"  # not drawn
SGD=$ROOT/ref/sgd/saccharomyces_cerevisiae.gff.gz   # SGD R64 annotation, downloaded by yeast235/05-region.sh
echo "[$(date -Is)] start run.sh: subset $SUB, lambda01:$A -> $D, figures -> $OUT"
mkdir -p "$D/input" "$D/align" "$D/syng"
rsync -a --prune-empty-dirs --include='*/' \
  --include='/steps.tsv' --include='/scripts.tsv' \
  --include='/region/*.tsv' --include='/region/*.bed' \
  --include="/region/$REGION_INPUT/*.similarity.tsv" --include="/region/$REGION_INPUT/*.pca.tsv" \
  --include="/region/$REGION_INPUT/*.refine.tsv" --include="/region/$REGION_INPUT/*.refine.support.bed" \
  --include="/region/$REGION_INPUT/*.refine.before.bed" --include="/region/$REGION_INPUT/*.refine.pieces.paf" \
  --include='/graph/*/partition.stats.tsv' --include='/graph/*/partitions.bed' --include='/graph/*/laced.check.tsv' \
  --include='/graph/chrV/gfa.check.tsv' --include='/graph/chrV/vcf_compare.tsv' --include='/graph/chrV/strict/strict.tsv' \
  --include='/genotype/score/summary.tsv' --include='/genotype/score/windows.tsv' --include='/genotype/score/rows.tsv' \
  --include='/genotype/*.readstats.tsv' \
  --include="/fig5/$FIG5_INPUT/depth.summary.txt" \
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
# Fig. 5a: haplotypes per species with a homolog along the nuclear chromosomes of three references, one per species (impg depth
# region mode, direct alignments, lists every homologous sequence per sample), in 1 kb bins. Centromeres: SGD GFF placed by exact
# match on REF, then projected with impg query -x onto the other references
F5=$A/fig5/$FIG5_INPUT
for R in $FIG5_REFS; do
  r=${R/\#/-}
  ssh lambda01 "set -euo pipefail; source $ROOT/scripts/config.sh
    awk -F'\t' -v OFS='\t' -v r='$R#' 'index(\$1, r) == 1 && \$1 !~ /#chrMT\$/ {print \$1, 0, \$2}' $ROOT/input/$SUB.fa.fai > $F5/$r.nuclear.bed
    idx=\$(awk -F'\t' '\$1 == \"$FIG5_INPUT\" {print \$2, \$3}' $A/inputs.tsv)
    echo \"[\$(date -Is)] impg depth -b $F5/$r.nuclear.bed (\$(wc -l < $F5/$r.nuclear.bed) chromosomes) on \$idx\" >&2
    \$IMPG depth -a \${idx% *} -i \${idx#* } -b $F5/$r.nuclear.bed -O $F5/region.$r -t \$THREADS 2> $F5/region.$r.depth.log
    echo \"[\$(date -Is)] $R: \$(grep -vc '^#' $F5/region.$r.depth.tsv) depth rows\" >&2"
  ssh lambda01 python3 -I - "$F5/region.$r.depth.tsv" "$ROOT/input/$SUB.species.tsv" 1000 < "$HERE/species_depth.py" > "$D/fig5/$FIG5_INPUT/species_depth.$r.1kb.tsv"
done
ssh lambda01 python3 -I - "$SGD" "$ROOT/input/$SUB.fa" "'$REF#'" < "$HERE/place_cen.py" > "$D/input/$SUB.cen.bed"
scp -q "$D/input/$SUB.cen.bed" "lambda01:$F5/cen.${REF/\#/-}.bed"
ssh lambda01 "set -euo pipefail; source $ROOT/scripts/config.sh
  idx=\$(awk -F'\t' '\$1 == \"$FIG5_INPUT\" {print \$2, \$3}' $A/inputs.tsv)
  \$IMPG query -a \${idx% *} -i \${idx#* } -b $F5/cen.${REF/\#/-}.bed -x -d 25k -o bedpe -t \$THREADS 2> $F5/cen.projected.log" > "$D/fig5/$FIG5_INPUT/cen.projected.bedpe"
wc -l "$D"/graph/var/*.tsv "$D"/fig5/introgression/best/*.tsv "$D/fig5/$FIG5_INPUT"/species_depth.*1kb.tsv "$D/input/$SUB.cen.bed" "$D/fig5/$FIG5_INPUT/cen.projected.bedpe"
echo "[$(date -Is)] copied $(find "$D" -type f | wc -l) files, $(du -sh "$D" | cut -f1)"
python3 "$HERE/plot_figures.py" "$D" "$OUT"
echo "[$(date -Is)] end run.sh"
