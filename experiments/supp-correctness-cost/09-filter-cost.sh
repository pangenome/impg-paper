#!/usr/bin/env bash
# What the four sets of FastGA alignments cost (PAFS in config.sh, here their copies on /moosefs), on one octopus node with no other job: impg index with 32 threads, then
# impg query -o bed -d 25k with one thread on the 7,191 regions, all together and by stratum. Three rounds, in each the four sets one after the other, with the PAF in the page cache.
# Usage: 09-filter-cost.sh submit NODE (octopus01) | 09-filter-cost.sh run (NODE)   ($D/regions.tsv is that of experiments/syng-vs-paf-settings on lambda01. Writes $D/cost.tsv and cost.done)
set -euxo pipefail
M=/moosefs/guarracino/tmp/impg-paper; D=$M/d25k-regions; R=/scratch/guarracino/tmp/impg-paper/d25k-regions
IMPG=/moosefs/guarracino/tools/impg-main-71b79f3/impg; TIME=$M/hprc-index/shredtools-env/bin/time; export TZ=Europe/Rome
if [ $1 = submit ]; then cp "$0" $D/; sbatch --parsable -p workers -w $2 --exclusive -J d25k.filter -o $D/cost.log --wrap "bash $D/$(basename "$0") run"; exit; fi
echo running > $D/cost.done; trap 'echo $? > $D/cost.done' EXIT
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start on $(hostname), $(nproc) CPUs, load $(cut -d' ' -f1-3 /proc/loadavg), $($IMPG --version), $(cat $(dirname $IMPG)/BUILD.txt)"
mkdir -p $R; cd $R; cp $M/ty48/fastga.paf paf.paf; for s in raw only1to1 onlyscaffold; do cp $M/depth-check/fastga.${s/raw/unfiltered}.paf paf.$s.paf; done; ls -l $R
for z in all unique ty subtelomere; do awk -F'\t' -v z=$z 'NR > 1 && (z == "all" || $3 == z) {print $5 "\t" $6 "\t" $7 "\t" $1}' $D/regions.tsv > $z.bed; done; wc -l *.bed
echo -e "set\tround\tstep\tthreads\twall_s\tuser_s\tsystem_s\tpeak_kib\tpaf_bytes\tindex_bytes\trows\tmd5" > $D/cost.tsv
tm() { # SET ROUND STEP THREADS command
  local s=$1 r=$2 k=$3 t=$4; shift 4; $TIME -f '%e\t%U\t%S\t%M' -o t "$@" -t $t > $s.$k.out 2> $s.$k.err
  echo -e "$s\t$r\t$k\t$t\t$(tail -1 t)\t$(stat -c %s $s.paf)\t$(stat -c %s $s.impg)\t$(wc -l < $s.$k.out)\t$(md5sum < $s.$k.out | cut -c1-32)" >> $D/cost.tsv; }
for r in 1 2 3; do for s in paf paf.only1to1 paf.onlyscaffold paf.raw; do
  log "round $r, $s"; cat $s.paf > /dev/null; tm $s $r index 32 $IMPG index -a $s.paf -i $s.impg -f
  for z in all unique ty subtelomere; do tm $s $r query.$z 1 $IMPG query -a $s.paf -i $s.impg -b $z.bed -d 25k -o bed; done
done; done
log "done: $(wc -l < $D/cost.tsv) rows"
