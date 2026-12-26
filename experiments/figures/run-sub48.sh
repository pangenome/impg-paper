#!/usr/bin/env bash
# Fig. 5 tables that experiments/sub48/results lacks, made on lambda01 with the commands of run.sh (impg 9d150ec, sub48 alignments and index),
# in ci-tmp/sub48/fig5-data/, then copied to data/sub48/. Usage: run-sub48.sh
set -euxo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); D=$HERE/data/sub48
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235; W=$Y/ci-tmp/sub48; O=$W/fig5-data
ssh lambda01 mkdir -p "$O/small"
scp -q "$HERE/species_depth.py" "$HERE/place_cen.py" "$HERE/../phr-untangle/phr_count.py" "lambda01:$O/"
ssh lambda01 "taskset -c 64-127,192-255 nice bash -s $Y $W $O" <<'EOF'
set -euxo pipefail
Y=$1 W=$2 O=$3 A=$2/analysis/sub48; source "$W/scripts-9d150ec/config.sh"; cd "$O"
F=$A/fig5/fastga.none.paf; FAI=$W/input/sub48.fa.fai
IFS=$'\t' read -r _ paf idx < "$A/inputs.tsv"
# a: haplotypes per species with a homolog along the nuclear chromosomes of three references, 1 kb bins
for r in S288C YPS138 CR85; do
  awk -F'\t' -v OFS='\t' -v r="$r#0#" 'index($1, r) == 1 && $1 !~ /#chrMT$/ {print $1, 0, $2}' "$FAI" > "$r-0.nuclear.bed"
  "$IMPG" depth -a "$paf" -i "$idx" -b "$r-0.nuclear.bed" -O "region.$r-0" -t 32 2> "region.$r-0.depth.log"
  python3 -I species_depth.py "region.$r-0.depth.tsv" "$W/input/sub48.species.tsv" 1000 > "small/species_depth.$r-0.1kb.tsv"
done
# a: centromeres of SGD on S288C, projected on the two other references
python3 -I place_cen.py "$Y/ref/sgd/saccharomyces_cerevisiae.gff.gz" "$W/input/sub48.fa" 'S288C#0#' > small/sub48.cen.bed
# a: the Ty2 element in the dip of the enlarged chromosome VI
python3 -I place_cen.py "$Y/ref/sgd/saccharomyces_cerevisiae.gff.gz" "$W/input/sub48.fa" 'S288C#0#' YFLWTy2-1 > small/ty2.bed
"$IMPG" query -a "$paf" -i "$idx" -b small/sub48.cen.bed -x -d 1000 -o bedpe -t 32 2> cen.projected.log > cen.projected.all.bedpe
awk -F'\t' '$1 ~ /^(YPS138|CR85)#0#/' cen.projected.all.bedpe > small/cen.projected.bedpe
# c: chromosomes of every 5 kb window of the first 60 kb of each sequence, rule of the PHR calls without the early stop;
# every window that the PHR calls also have must be the same line
python3 -I phr_count.py --bedpe "$F/phr.bedpe" --cut-points "$F/phr.cuts.tsv" --window 5000 --max 60000 --min-count 5 --min-diff-chrs 2 \
  --min-consecutive-stop 99 --chromosome-map "$A/fig5/chromosomes.parm.tsv" --per-window-output left60.windows.tsv > left60.tsv
comm -23 <(awk -F'\t' '$4 < 60000' "$F/phr.parm.windows.tsv" | sort) <(sort left60.windows.tsv) > left60.differ.tsv
echo "windows of the PHR calls: $(awk -F'\t' '$4 < 60000' "$F/phr.parm.windows.tsv" | wc -l), not in left60.windows.tsv: $(wc -l < left60.differ.tsv)"
[ ! -s left60.differ.tsv ]
awk -F'\t' 'NR == 1 || $3 == "chrVI"' left60.windows.tsv > small/left60.chrVI.windows.tsv
# d: best homolog of every 1 kb window of the introgression control contigs
for c in AIS#2#chrVI AIS#2#chrVII AIS#1#chrIV; do
  IFS='#' read -r s h k <<< "$c"
  awk -F'\t' -v c="$c" '$1 == c && $10 == 1' "$F/untangle/$s-$h.bedpe" | cut -f1-7 > "small/best.$s-$h.$k.tsv"
done
cp -p "$FAI" "$W/input/sub48.species.tsv" small/
wc -l ./*.* small/*
EOF
mkdir -p "$D"
rsync -a "lambda01:$O/small/" "$D/"
ls -l "$D"
