#!/usr/bin/env bash
# Samples per base from the PAF files (mask.cpp): NAME.mask by aligned columns, NAME.ext.mask by extents. For the PAF of the paper: col.mask and ext.mask.
# fastga: the PAF of the paper, FastGA without the filter (raw) and with only one of its two steps (PAF files of experiments/sub48/ty, 02-raw.sh and 05-stages.sh),
# the reason of each sample that impg depth leaves out (claims.cpp), a control of mask.cpp with bedtools, and the bases with two or more alignments to one haplotype (two.tsv).
# columns.tsv: records and aligned columns of each file, and the columns that disagree with the bases of the sequences.
# Usage: sbatch -p allnodes -w octopus02 -c 24 --mem 120G --wrap "bash 04-masks.sh fastga"   (or the names of the minimap2 settings)
set -euxo pipefail
export TZ=CET-1
W=/moosefs/guarracino/tmp/impg-paper/depth-check; IN=/moosefs/guarracino/tmp/impg-paper/night-recheck/input; S=/scratch/guarracino/tmp/impg-paper/depth-check
T=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin; NP=/moosefs/guarracino/tools/env-numpy/bin/python3
trap 'touch "$W/04.$1.failed"' ERR
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $S/masks $S/control $W/out; cd $S
log "start $1 on $(hostname), $(df --output=avail -BG . | tail -1) free"
for f in sub48.fa sub48.fa.fai; do cmp -s $IN/$f $f || cp $IN/$f $f; done
mask() { # name of the mask, mode (mask.cpp), PAF files
  local n=$1 mode=$2; shift 2; rm -f masks/$n.mask*
  cat "$@" | split -n r/12 --filter="$W/bin/mask sub48.fa.fai sub48.fa masks/$n.mask $mode" - 2> control/$n.err; cat control/$n.err >&2
  [ "$mode" = ext ] || awk -v OFS='\t' -v n="$n" '/^mask /{r += $3; e += $5; x += $8; w += $11} END {printf "%s\t%.0f\t%.0f\t%.0f\t%.0f\n", n, r, e, x, w}' control/$n.err > control/$n.columns.tsv
  log "$n done"; }
case $1 in
fastga)
  # every filtered FastGA record is in the unfiltered file
  awk -F'\t' '{k = $1 FS $3 FS $4 FS $5 FS $6 FS $8 FS $9} NR == FNR {n[k]++; next} !(k in n) {bad++} END {print FNR " filtered records, " bad + 0 " not in the unfiltered file" > "/dev/stderr"; exit bad > 0}' <(cut -f1-9 $W/fastga.unfiltered.paf) <(cut -f1-9 $IN/sub48.paf)
  mask ext ext $IN/sub48.paf
  mask col col $IN/sub48.paf
  for x in raw=unfiltered only1to1=only1to1 onlyscaffold=onlyscaffold; do mask ${x%=*} col $W/fastga.${x#*=}.paf; mask ${x%=*}.ext ext $W/fastga.${x#*=}.paf; done
  mask two copies $IN/sub48.paf; rm control/two.columns.tsv
  $NP -I $W/scripts/two.py sub48.fa.fai masks/two.mask > $W/out/two.tsv
  rm masks/two.mask.*; log "two.tsv done"
  rm -f masks/claims.*
  split -n r/12 --filter="$W/bin/claims sub48.fa.fai $W/depth/nomerge masks/claims" $IN/sub48.paf
  log "claims done"
  awk -F'\t' -v OFS='\t' '{split($1, q, "#"); split($6, t, "#"); print $1 "@" t[1], $3, $4; print $6 "@" q[1], $8, $9}' $IN/sub48.paf | LC_ALL=C sort --parallel=12 -S 20G -k1,1 -k2,2n | $T/bedtools merge -i - > control/ext.bed
  $NP -I $W/scripts/control.py sub48.fa.fai masks/ext.mask control/ext.bed ;;
*) for s in "$@"; do [ "$(ls "$s"/*.paf | wc -l)" = 48 ]; mask "$s" col "$s"/*.paf; mask "$s.ext" ext "$s"/*.paf; done ;;
esac
{ printf 'alignments\trecords\tequal_columns\tmismatch_columns\tcolumns_that_disagree_with_the_bases\n'; cat control/*.columns.tsv; } > $W/out/columns.tsv
log "end"; touch "$W/04.$1.done"
