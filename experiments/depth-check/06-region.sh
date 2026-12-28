#!/usr/bin/env bash
# impg depth in region mode, with every whole sequence as a region: all samples with a homolog, no limit of one row per base and no merging. Compared with our own count of the same PAF.
# region.tsv: the PAF of the paper. region.unfiltered.tsv: the FastGA alignments before the filter of impg align.
# impg stops with an error on a sequence without any alignment (no_alignment.txt), so we leave these out of the BED file and region.py counts them as one sample.
# Usage: sbatch -p allnodes -w octopus02 -c 12 --mem 100G --wrap "bash 06-region.sh"   (after 01-depth.sh and 04-masks.sh fastga)
set -euxo pipefail
export TZ=CET-1
W=/moosefs/guarracino/tmp/impg-paper/depth-check; IN=/moosefs/guarracino/tmp/impg-paper/night-recheck/input; S=/scratch/guarracino/tmp/impg-paper/depth-check
I=/moosefs/guarracino/tools/impg-main-46ffa18/impg
trap 'touch "$W/06.failed"' ERR
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
region() { # PAF, index, mask of its record extents, name of the table
  rm -f $S/masks/hap.mask; split -n r/12 --filter="$W/bin/mask $S/sub48.fa.fai $S/sub48.fa $S/masks/hap.mask hap" $1
  local bed=$W/depth/$4.sequences.bed
  awk -F'\t' -v OFS='\t' 'NR == FNR {in_paf[$1]; in_paf[$6]; next} $1 in in_paf {print $1, 0, $2}' $1 $IN/sub48.fa.fai > $bed
  log "$4: $(wc -l < $bed) of $(wc -l < $IN/sub48.fa.fai) sequences have an alignment, the others are not in the BED file"
  $I depth -a $1 -i $2 -b $bed -t 12 2> $W/depth/$4.log | /moosefs/guarracino/tools/env-numpy/bin/python3 -I $W/scripts/region.py $IN/sub48.fa.fai $3 $S/masks/hap.mask > $W/out/$4.tsv; log "$4 done"
}
mkdir -p $W/out; log "start"
# what impg depth -b says for each sequence without an alignment
awk -F'\t' -v OFS='\t' 'NR == FNR {in_paf[$1]; in_paf[$6]; next} !($1 in in_paf) {print $1, 0, $2}' $IN/sub48.paf $IN/sub48.fa.fai > $W/depth/no_alignment.regions
while read -r r; do
  if $I depth -a $IN/sub48.paf -i $W/depth/sub48.impg -b <(echo "$r") -t 12 > $W/depth/no_alignment.out 2> $W/depth/no_alignment.log < /dev/null; then echo "$r: $(wc -l < $W/depth/no_alignment.out) lines of output"
  else echo "$r: exit code $?, $(grep -o "Sequence '.*' not found in index" $W/depth/no_alignment.log)"; fi
done < $W/depth/no_alignment.regions > $W/out/no_alignment.txt; log "$(wc -l < $W/out/no_alignment.txt) sequences without an alignment tried"
region $IN/sub48.paf $W/depth/sub48.impg $S/masks/ext.mask region
$I index -a $W/fastga.unfiltered.paf -i $W/depth/unfiltered.impg --sequence-files $IN/sub48.fa -f -t 12 2> $W/depth/unfiltered.index.log; log "index of the unfiltered PAF done"
region $W/fastga.unfiltered.paf $W/depth/unfiltered.impg $S/masks/raw.ext.mask region.unfiltered
rm $S/masks/hap.mask; log "end"; touch "$W/06.done"
