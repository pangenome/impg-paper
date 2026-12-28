#!/usr/bin/env bash
# A count without any aligner: samples that share an exact k-mer that covers the base (kmers.cpp), k = 31 and 101, and the share of these homologs that each count has (kmers.py).
# Usage: sbatch -p allnodes -w octopus02 -c 4 --mem 60G --wrap "bash 08-kmers.sh asm20 sens all.asm20 all.sens"   (after 04-masks.sh)
set -euxo pipefail
export TZ=CET-1
W=/moosefs/guarracino/tmp/impg-paper/depth-check; S=/scratch/guarracino/tmp/impg-paper/depth-check; SP=/moosefs/guarracino/tmp/impg-paper/sub48-y3/input/sub48.species.tsv
trap 'touch "$W/08.failed"' ERR
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $W/out; cd $S
one() { local k=$1; shift; rm -f masks/k$k.mask; $W/bin/kmers sub48.fa.fai sub48.fa $k masks/k$k.mask; log "k$k mask done"
  /moosefs/guarracino/tools/env-numpy/bin/python3 -I $W/scripts/kmers.py sub48.fa.fai $SP $W/depth masks $W/places/places.bed $k paper nomerge ext col raw.ext raw only1to1 onlyscaffold $(for s in "$@"; do echo $s.ext $s; done) > $W/out/kmers.$k.tsv; log "k$k done"; }
log "start"; one 31 "$@" & a=$!; one 101 "$@"; wait $a
{ cat $W/out/kmers.31.tsv; tail -n +2 $W/out/kmers.101.tsv; } > $W/out/kmers.tsv; rm $W/out/kmers.31.tsv $W/out/kmers.101.tsv
log "end"; touch "$W/08.done"
