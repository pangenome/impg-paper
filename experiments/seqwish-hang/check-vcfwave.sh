#!/usr/bin/env bash
# Check that the record-parallel vcfwave wrapper writes the same bytes as serial vcfwave b118a9b: rerun it on the chrV
# 5,4,6,2,24,1 impg input of the povu-b9ac5d6-wave run (serial output impg.wave.vcf, 1 h 34 min) and compare md5.
# Usage: check-vcfwave.sh   (on octopus02)
set -euxo pipefail
X=$(dirname "$(readlink -f "$0")")
S=/scratch/guarracino/tmp/impg-paper/indels/poa-scores/chrV/5_4_6_2_24_1/povu-b9ac5d6-wave/strict/norm
O=/scratch/guarracino/tmp/impg-paper/seqwish-hang/check-vcfwave; mkdir -p $O; cd $O
cp $S/impg.lv0.raw.vcf .
t0=$(date +%s); VCFWAVE_CHUNKS=40 $X/vcfwave -t 16 --quiet -p 0,19,39,3,39,3 impg.lv0.raw.vcf > impg.wave.vcf 2> impg.wave.log; t1=$(date +%s)
echo "wrapper wall $((t1 - t0)) s"
md5sum impg.wave.vcf $S/impg.wave.vcf
cmp impg.wave.vcf $S/impg.wave.vcf && echo IDENTICAL
