#!/usr/bin/env bash
# Region BEDs of the COSIGT comparison.
# all.bed: the S288C#0 windows that impg d98a430 genotype-infer called for sim.30 (experiments/yeast235/08-genotype.sh),
# taken from columns chrom, start, end of the mosaic, chrMT left out, name = "p" + impg partition label ('#' -> '_').
# genotype-infer builds its windows from partitions.ref-first.bed: per partition, the rows on the contig of the first
# (longest S288C#0) row, merged when they touch; a partition with several such blocks gives windows <label>#part<i>.
# first.bed: CUP1 and one single-copy region, the two regions of the first COSIGT run.
# Usage: 00-regions.sh   (lambda01; writes $W/scripts/all.bed and $W/scripts/first.bed, stops if an existing copy differs)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-check
M=$ROOT/analysis/yeast12/genotype/sim.30.mosaic.tsv
log "start regions from $M"
grep -v '^#' "$M" | awk -F'\t' -v OFS='\t' '$3 ~ /^S288C#0#/ && $3 != "S288C#0#chrMT" {c = $3; sub(/^S288C#0#/, "", c); l = $2; gsub(/#/, "_", l); print c, $4, $5, "p" l}' \
  | sort -u | sort -k1,1V -k2,2n > "$W/scripts/all.bed.new"
printf 'chrVIII\t213042\t233213\tCUP1\nchrII\t500155\t600177\tsingle_copy_p7\n' > "$W/scripts/first.bed.new"
for b in all first; do
  if [ -f "$W/scripts/$b.bed" ]; then cmp "$W/scripts/$b.bed" "$W/scripts/$b.bed.new" || { log "$b.bed differs from the rebuilt one"; exit 1; }; fi
  mv "$W/scripts/$b.bed.new" "$W/scripts/$b.bed"
  log "$b.bed: $(wc -l < "$W/scripts/$b.bed") regions, length min/median/max $(awk '{print $3 - $2}' "$W/scripts/$b.bed" | sort -n | awk '{a[NR] = $1} END {print a[1] "/" (NR % 2 ? a[(NR + 1) / 2] : (a[NR / 2] + a[NR / 2 + 1]) / 2) "/" a[NR]}'), under 10 kb $(awk '$3 - $2 < 10000' "$W/scripts/$b.bed" | wc -l)"
done
log "end regions"
