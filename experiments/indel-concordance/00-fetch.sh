#!/usr/bin/env bash
# Copy the yeast12nd chrV inputs (impg 14b4840 graph and gfa2vcf VCF with povu bf2630b, PGGB 0.7.2 -p 75 graph and
# vg deconstruct VCF, the chrV FASTA of 12 haplotypes) from lambda01 to octopus02 scratch. Usage: 00-fetch.sh (on octopus02)
set -euxo pipefail
export TZ=MST7
D=${D:-/scratch/guarracino/tmp/impg-paper/indels}; mkdir -p "$D/in"; cd "$D/in"
S=lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/analysis/yeast12nd/graph/chrV; P=chrV.fa.gz.d43b9fa.11fba48.719d4a5.smooth
rsync -a $S/impg.vcf $S/impg.gfa $S/chrV.fa.gz $S/chrV.fa.gz.fai $S/chrV.fa.gz.gzi $S/impg.norm.vcf $S/pggb.norm.vcf \
  $S/impg.graph.log $S/pggb.log $S/pggb/$P.final.S288C.vcf $S/pggb/$P.final.gfa $S/pggb/$P.12-12-2026_205344.params.yml \
  $S/pggb/$P.12-12-2026_205344.log .
ls -la >&2
echo "[$(date '+%F %T %Z')] end 00-fetch" >&2
