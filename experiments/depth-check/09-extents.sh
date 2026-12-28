#!/usr/bin/env bash
# The four classes with each base once, for every set of alignments, by extents (as impg counts) and by aligned columns (extents.py).
# Usage: sbatch -p allnodes -w octopus02 -c 2 --mem 60G --wrap "bash 09-extents.sh asm20 sens all.asm20 all.sens"   (after 04-masks.sh)
set -euxo pipefail
export TZ=CET-1
W=/moosefs/guarracino/tmp/impg-paper/depth-check; S=/scratch/guarracino/tmp/impg-paper/depth-check
trap 'touch "$W/09.failed"' ERR
/moosefs/guarracino/tools/env-numpy/bin/python3 -I $W/scripts/extents.py $S/sub48.fa.fai $S/masks $W/places/places.bed $W/places/groups.tsv "$@" > $W/out/extents.tsv
echo "[$(date '+%F %T %Z')] end" >&2; touch "$W/09.done"
