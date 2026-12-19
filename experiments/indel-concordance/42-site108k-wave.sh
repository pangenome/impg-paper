#!/usr/bin/env bash
# vcfwave on the 108,235 bp LV=0 record of the impg 69a9964 yeast12nd chrV graph (S288C chrV:386,530), with the default inversion
# check (-I 64) and with it off (-I 1000000000): which ALT alleles vcfwave flags INV and keeps whole, and how many records it writes.
# octopus07. Usage: 42-site108k-wave.sh THREADS
set -euxo pipefail
T=$1; TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time; W=/scratch/guarracino/tmp/impg-paper/site108k; F=/scratch/guarracino/tmp/impg-paper/fig3-69a9964/chrV/strict/norm
G=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin; export PATH=$G:$PATH; VW=/moosefs/guarracino/tools/vcflib-b6f022c/vcfwave
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $W/wave; cd $W/wave
log "start 42: vcfwave $VW (md5 $(md5sum < $VW | cut -c1-12)), input $F/impg.lv0.raw.vcf ($(grep -vc '^#' $F/impg.lv0.raw.vcf) records)"
awk -F'\t' '/^#/ || ($2 == 386530 && length($4) == 108235)' $F/impg.lv0.raw.vcf > site.vcf
log "site.vcf: $(grep -vc '^#' site.vcf) record"
for m in "default=" "noinv=-I 1000000000"; do
  n=${m%%=*}
  $TIME -v $VW -t $T --quiet -p 0,19,39,3,39,3 ${m#*=} site.vcf > $n.vcf 2> $n.log
  log "$n: $(grep -vc '^#' $n.vcf) records, $(grep -c 'INV=YES' $n.vcf) with INV=YES, $(grep 'Elapsed' $n.log | tr -s ' '), $(grep 'Maximum resident' $n.log | tr -s ' ')"
done
log "end 42"
