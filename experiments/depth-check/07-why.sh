#!/usr/bin/env bash
# Why one aligner lacks alignments of the other.
# FastGA with more seeds and with lower limits, each of the 48 haplotypes against an index of all 48, no filter. impg align runs FastGA -H -f2, which keeps the seeds that occur fewer than 2 times
# in the target haplotype and at most 2 x 48 times in all targets together (choose_seeds in FastGA.c). Here: f2 (control), f2R (all 48 against one haplotype, so the second limit is gone), f2S (seeds from both sides, -S), f10, f50,
# and low: -f50 with a lower limit for the identity (-i.6 instead of .7, -i.55 took more than 300 s per haplotype instead of 15) and half of the seed coverage of a chain (-c42 instead of 85).
# impg align gives FastGA one file, which it aligns to itself. We give it two, one haplotype and all, to save disk, and then it takes the k-mers of only one strand of the query and finds less.
# seeds.runs.tsv: records and aligned columns of each run. seeds.tsv: pairs of base and sample that minimap2 sens has and FastGA before the filter lacks, and those that each run finds.
# why.tsv: copies and identity of the aligned columns of one aligner, and the first set of the other aligner that has them.
# Usage: sbatch -p allnodes -w octopus02 -c 24 --mem 150G --wrap "bash 07-why.sh"   (after 05-compare.sh)
set -euxo pipefail
export TZ=CET-1
export W=/moosefs/guarracino/tmp/impg-paper/depth-check; S=/scratch/guarracino/tmp/impg-paper/depth-check; SP=/moosefs/guarracino/tmp/impg-paper/sub48-y3/input/sub48.species.tsv
export PATH=/moosefs/guarracino/tools/impg-main-e6a5f90:$PATH   # the FastGA of the unfiltered PAF
trap 'touch "$W/07.failed"' ERR
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $W/out $S/seeds/tmp $S/seeds/log; cd $S/seeds; log "start on $(hostname), $(df --output=avail -BG . | tail -1) free"
ln -sf ../sub48.fa all.fa; FAtoGDB all.fa; GIXmake -T$SLURM_CPUS_PER_TASK -Ptmp all; log "index of all haplotypes done"
one() { # name of the run, haplotype, options and the two files of FastGA, with H for the file of the haplotype
  local n=$1 h=$2; shift 2; mkdir -p "tmp/$n.$h"
  { FastGA -pafx "-Ptmp/$n.$h" -T8 -H "${@/#H/../fa/$h.fa}" | "$W/bin/mask" ../sub48.fa.fai ../sub48.fa "$n.mask" col; } 2> "log/$n.$h.err"
  rmdir "tmp/$n.$h"; }
export -f one
run() { # name of the run, options and files as above
  local n=$1; shift; rm -f "$n.mask" log/$n.*.err
  xargs -P $((SLURM_CPUS_PER_TASK / 8)) -I{} bash -euo pipefail -c 'one "$@"' _ "$n" {} "$@" < ../haplotypes.txt
  awk -v n="$n" -v o="-H $*" '/^mask /{r += $3; c += $5 + $8; h++} END {printf "%s\t%s\t%d\t%d\t%.0f\n", n, o, h, r, c}' log/$n.*.err >> $W/out/seeds.runs.tsv
  log "$(tail -n 1 $W/out/seeds.runs.tsv), $(df --output=avail -BG . | tail -1) free"; }
printf 'run\toptions\thaplotypes\trecords\taligned_columns\n' > $W/out/seeds.runs.tsv
run f2 -f2 H all; run f2R -f2 all H; run f2S -f2 -S H all; run f10 -f10 H all; run f50 -f50 H all; run low -f50 -i.6 -c42 H all
/moosefs/guarracino/tools/env-numpy/bin/python3 -I $W/scripts/seeds.py ../sub48.fa.fai ../masks . f2 f2R f2S f10 f50 low > $W/out/seeds.tsv; log "seeds.tsv done"
cd $S
why() { # name of the table, sets to look in; PAF on stdin
  local t=$1; shift; split -n r/12 --filter="$W/bin/why sub48.fa.fai masks/copies $SP $*" - | awk -F'\t' -v OFS='\t' -v t="$t" '{n[$1 FS $2 FS $3 FS $4 FS $5] += $6} END {for (k in n) printf "%s\t%s\t%.0f\n", t, k, n[k]}' | LC_ALL=C sort; log "$t done"; }
{ printf 'columns_of\tfirst_set_that_has_the_column\tspecies\tspecies_of_the_sample\tcopies\tidentity\tcolumns_seen_from_both_sides\n'
  cat sens/*.paf | why "minimap2 sens, looked up in FastGA" masks/raw.mask masks/raw.ext.mask seeds/f2R.mask seeds/f2S.mask seeds/f10.mask seeds/f50.mask seeds/low.mask
  why "FastGA alignments of the paper, looked up in minimap2 sens" masks/sens.mask masks/sens.ext.mask masks/all.sens.mask < /moosefs/guarracino/tmp/impg-paper/night-recheck/input/sub48.paf
  why "FastGA alignments of the paper, looked up in minimap2 asm20" masks/asm20.mask masks/asm20.ext.mask masks/all.asm20.mask masks/sens.mask < /moosefs/guarracino/tmp/impg-paper/night-recheck/input/sub48.paf; } > $W/out/why.tsv
rm -r $S/seeds/tmp $S/seeds/all.* $S/seeds/.all.*; log "end"; touch "$W/07.done"
