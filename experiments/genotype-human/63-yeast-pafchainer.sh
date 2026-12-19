#!/usr/bin/env bash
# Does merging FastGA's overlapping pieces with pafchainer help graph construction in general? yeast12nd chrV (12 haplotypes, the Fig. 3d input),
# impg main 4c9ab4f (the Fig. 3d build). FastGA PAF from `impg align` (impg's default aligner and filter), tagged with 60-paf-chain-tags.py and merged
# with pafchainer, both checked with 61-paf-validate.py; then `impg graph -a PAF --no-filter --deterministic` on each PAF (and `impg graph`
# without -a, as Fig. 3d), size and loops (64-gfa-loops.py), path check (yeast235/gfa_check.py), gfa2vcf and the strict comparison with the
# PGGB graph of Fig. 3d (indel-concordance/strict-compare.sh). octopus01. Usage: 63-yeast-pafchainer.sh PAFCHAINER SCRIPTS THREADS
# Run on tux06 and octopus01 under the earlier names 53-paf-chain-tags.py, 54-paf-validate.py, 55-pafchainer-case.sh, 56-yeast-pafchainer.sh, 57-gfa-loops.py, 58-breaks-all.sh (renamed: 53-57 were taken by the holdout scripts).
set -euxo pipefail
PCH=$1; S=$2; T=$3
W=/tmp/impg-paper/pafchainer-yeast; IMPGDIR=/moosefs/guarracino/tools/impg-main-4c9ab4f; G=$S/genotype-human
P=chrV.fa.gz.d43b9fa.11fba48.719d4a5.smooth.final
export PATH=$IMPGDIR:/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH VCFWAVE=$W/vcflib/vcfwave VCFWAVE_OPTS='-p 0,19,39,3,39,3'
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $W/in; cd $W
log "start: impg $(cat $IMPGDIR/BUILD.txt), pafchainer $PCH, scripts $S, threads $T"
rsync -a octopus02:/scratch/guarracino/tmp/impg-paper/fig3d-4c9ab4f/in/ in/
printf '%s  %s\n' 0697a49b18a2063053b81a545f5c1651 in/chrV.fa.gz 86271bb2804fef89cf8f38ab24ca0a7d in/$P.gfa cbe6161996d1256b20db0900e76e017c in/$P.S288C.vcf | md5sum -c
zcat in/chrV.fa.gz > in/chrV.fa
impg align --sequence-files in/chrV.fa.gz --format paf -o align --temp-dir $W -t $T > align.log 2>&1; cp align/alignments.paf default.paf
python3 -I $G/60-paf-chain-tags.py default.paf 1000 10000 > tagged.paf 2> tags.log; cat tags.log >&2
rm -f tagged.paf.cidx; /gnu/store/310psr9h9kzzd4lbssxrzjg53zhqjxrq-time-1.9/bin/time -f '%e\t%U\t%M' -o pafchainer.time $PCH -p tagged.paf -q in/chrV.fa -t in/chrV.fa --threads $T -v 1 -o chained.paf 2> pafchainer.log
log "pafchainer wall/user/RSS: $(tr '\t' ' ' < pafchainer.time)"
: > validate.tsv; for k in default chained; do python3 -I $G/61-paf-validate.py in/chrV.fa $k.paf $k >> validate.tsv; done
: > loops.tsv
for k in nopaf default chained; do
  mkdir -p $k; cd $k
  if [ -s impg.vcf ]; then log "$k: graph and VCF of an earlier run kept"   # a rerun after the strict step was stopped
  elif [ $k = nopaf ]; then impg graph --sequence-files ../in/chrV.fa.gz -g impg.gfa --temp-dir $W --deterministic -t $T > graph.log 2>&1
  else impg graph -a ../$k.paf --no-filter --sequence-files ../in/chrV.fa.gz -g impg.gfa --temp-dir $W --deterministic -t $T > graph.log 2>&1; fi
  python3 -I $G/64-gfa-loops.py impg.gfa $k >> ../loops.tsv
  python3 -I $S/yeast235/gfa_check.py impg.gfa ../in/chrV.fa.gz > gfa.check.tsv 2> gfa.check.log
  REFP=$(awk -F'\t' '$1 == "P" && index($2, "S288C#0#chrV") == 1 {print $2; exit}' impg.gfa)
  [ -s impg.vcf ] || impg gfa2vcf -g impg.gfa -r "$REFP" -o impg.vcf -t $T > gfa2vcf.log 2>&1
  log "$k: $(tail -1 ../loops.tsv), $(grep -vc '^#' impg.vcf) VCF records, gfa md5 $(md5sum < impg.gfa | cut -c1-12)"
  cd $W
done
# nopaf is byte-identical to the Fig. 3d graph (md5 443bf87f1866): its strict comparison is fig3d-strict's; the other two run in parallel
[ "$(md5sum < nopaf/impg.gfa | cut -c1-12)" = 443bf87f1866 ]
rsync -a octopus02:/scratch/guarracino/tmp/impg-paper/fig3d-4c9ab4f/strict/strict.tsv nopaf/strict.fig3d.tsv
# default is byte-identical too (impg align + graph -a reproduces impg graph); chained runs on octopus02: the strict VCFs need over 20 GB (Fig. 3d: 10.5 GB
# impg.strict.vcf) and octopus01 /tmp filled up (63 GB disk) in the first try, which we stopped
[ "$(md5sum < default/impg.gfa | cut -c1-12)" = 443bf87f1866 ]
O=octopus02:/scratch/guarracino/tmp/impg-paper/pafchainer-yeast
ssh octopus02 mkdir -p /scratch/guarracino/tmp/impg-paper/pafchainer-yeast/chained
rsync -a in $S $O/; rsync -a chained/impg.vcf chained/impg.gfa $O/chained/
REFP=$(awk -F'\t' '$1 == "P" && index($2, "S288C#0#chrV") == 1 {print $2; exit}' chained/impg.gfa)
ssh octopus02 "cd /scratch/guarracino/tmp/impg-paper/pafchainer-yeast/chained && VCFWAVE_OPTS='-p 0,19,39,3,39,3' bash ../scripts/indel-concordance/strict-compare.sh impg.vcf impg.gfa ../in/$P.S288C.vcf ../in/$P.gfa ../in/chrV.fa.gz '$REFP' strict > strict.log 2>&1"
rsync -a $O/chained/strict/strict.tsv chained/strict.tsv
log "end"; echo 0 > run.done
