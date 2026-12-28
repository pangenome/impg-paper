#!/usr/bin/env bash
# Panels of the other tests: number of graphs with a path of GRCh38, which lost.py needs. Only path names are read.
set -euo pipefail
M=/moosefs/guarracino/impg-paper
for p in genotype-human-new/cmrg-hprc genotype-human-new/cmrg-new genotype-human-new/sv-new genotype-human-sv; do for i in impgd impgw; do
  find $M/$p/graphs/$i -name g.gfa | xargs -P 8 -I{} sh -c 'echo "$(grep "^P" {} | cut -f2 | grep -ci "^grch38" || true)"' | sort | uniq -c | awk -v p="$p $i" '{print p": "$1" graphs with "$2" paths of GRCh38"}'
done; done
