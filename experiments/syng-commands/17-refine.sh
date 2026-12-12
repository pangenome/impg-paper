#!/usr/bin/env bash
# impg refine of the gene regions (experiments/genotype-genes, complex and all sets) on the FastGA PAF and on the SYNG index, with
# COSIGT's settings as in genotype-genes/13-refine-compare.sh, then the regions whose window or support differ (refine_cause.py windows).
# Reads genotype-genes inputs only. Usage: 17-refine.sh <build name>   (writes $W/refine/<build>)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
U=$W/bin/$1.impg; O=$W/refine/$1; mkdir -p $O
GG=$B/ci-tmp/genotype-genes; D=$GG/regions; K=$B/ci-tmp/syncmer-k/k63
log "start: $U ($($U --version)), PAF $PAF (FASTGA_PAF of genotype-genes), $THREADS threads on cores $CORES"
COMMON=(--span-bp 1000 --pansn-mode haplotype --extension-step 10000 -t $THREADS -d 200000)
for set in complex all; do
  for i in paf syng; do
    A=(-a $PAF -i $PAF.impg --subset-sequence-list $D/panel.contigs.txt)
    [ $i = syng ] && A=(-a $K/yeast12-cer.k63.syng --syng-max-chain-gap $GAP --sequence-files $B/input/yeast12-cer.fa)
    taskset -c $CORES /usr/bin/time -f "%e %M" -o $O/$set.$i.time $U refine -b $D/$set.pre.bed "${COMMON[@]}" "${A[@]}" \
      --support-output $O/$set.$i.support.bed > $O/$set.$i.refine.tsv 2> $O/$set.$i.refine.log
    log "$set $i: $(grep -vc '^#' $O/$set.$i.refine.tsv) rows for $(wc -l < $D/$set.pre.bed) regions, $(cat $O/$set.$i.time) (s, kB)"
  done
  /usr/bin/python3 -I $GG/scripts/refine_cause.py windows $D/$set.pre.bed $O/$set.paf.refine.tsv $O/$set.syng.refine.tsv > $O/$set.cause.bed 2> $O/$set.cause.log
  log "$set: $(tail -1 $O/$set.cause.log)"
done
log end
