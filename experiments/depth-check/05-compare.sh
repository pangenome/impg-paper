#!/usr/bin/env bash
# Copies of each base in every other haplotype, and impg depth against the independent sample sets (compare.cpp), by extents and by aligned columns.
# Usage: sbatch -p allnodes -w octopus02 -c 24 --mem 130G --wrap "bash 05-compare.sh asm20 sens all.asm20 all.sens"   (after 04-masks.sh, the last setting keeps all chains and gives the copies of each base)
set -euxo pipefail
export TZ=CET-1
W=/moosefs/guarracino/tmp/impg-paper/depth-check; S=/scratch/guarracino/tmp/impg-paper/depth-check
SP=/moosefs/guarracino/tmp/impg-paper/sub48-y3/input/sub48.species.tsv; NP=/moosefs/guarracino/tools/env-numpy/bin/python3
trap 'touch "$W/05.failed"' ERR
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $W/out; cd $S
sed 's/^\(AIS#.\t\)Saccharomyces cerevisiae$/\1Saccharomyces AIS/' $SP > $W/places/groups.tsv   # AIS is the only sample with two haplotypes
[ "$(grep -c 'Saccharomyces AIS' $W/places/groups.tsv)" = 2 ]
log "copies of each base in every other haplotype, from ${!#}"; rm -f masks/copies.*
cat "${!#}"/*.paf | split -n r/12 --filter="$W/bin/mask sub48.fa.fai sub48.fa masks/copies copies" -
log "compare with $*"
$W/bin/compare sub48.fa.fai $W/depth masks $W/places/places.bed $W/places/groups.tsv $W/out "$@"; log "compare done"
$NP -I $W/scripts/merge.py $W/depth > $W/out/merge.tsv
$NP -I $W/scripts/dropped.py sub48.fa.fai $W/depth masks > $W/out/dropped.tsv
$NP -I $W/scripts/coverage.py sub48.fa.fai $SP masks ext col raw.ext raw only1to1 onlyscaffold $(for s in "$@"; do echo $s.ext $s; done) > $W/out/coverage.tsv
$NP -I $W/scripts/ends.py sub48.fa.fai masks ext raw.ext sens.ext > $W/out/ends.tsv
gzip -nf $W/out/{classes,matrix,pairs}.tsv
log "end"; touch "$W/05.done"
