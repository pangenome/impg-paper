#!/usr/bin/env bash
# Does pafchainer make the yeast12nd chrV graph less problematic (bridge nodes, the 170 kb LV=0 site of impg 32933b8)? Same host (octopus07),
# impg main 32933b8, --deterministic, 32 threads for every graph. FastGA PAF from `impg align` (impg graph's aligner and sweepga filter:
# 1:1, plane sweep 0.95, scaffold jump 50k, mass 10k; `impg graph -a` of it must give the fig3-32933b8 graph byte for byte).
# Graphs: default (FastGA PAF), chained (60-paf-chain-tags.py 1000 10000 + pafchainer fix/chain-checks 1a3e682), bestraw (longest record per
# ordered pair of the FastGA PAF), best (the same on the chained PAF), wfmash (impg graph --aligner wfmash, as viz170k-wfmash; octopus07 lacks wfmash's libgsl.so.23, libgslcblas.so.0, libhts.so.3, libjemalloc.so.2,
# so /tmp/impg-paper/wfmash-libs holds the octopus01 copies).
# Path steps with no L line are added as 0M links (68-gfa-missing-links.py) before gfa2vcf. Every PAF is checked with pafcheck against the sequences before use (exit 1 stops the run). Per graph: size and loops (64-gfa-loops.py),
# path check (gfa_check.py), bridge nodes (bridges.py S288C#0#chrV 5000, whole chrV and 80,768-251,170), largest LV=0 site of impg gfa2vcf
# (sitewin.py), strict comparison with PGGB -p 75 (strict-compare.sh). Usage: 66-yeast-bridges.sh SCRIPTDIR PAFCHAINER   (on octopus07)
set -euxo pipefail
export TZ=CET-1   # the laptop's zone (CET, UTC+1); octopus lacks the tzdata zone files
S=$(readlink -f "$1"); PCH=$2; T=32; G=$S/genotype-human; IC=$S/indel-concordance
IMPGDIR=/moosefs/guarracino/tools/impg-main-32933b8
export PATH=$IMPGDIR:/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH VCFWAVE=/moosefs/guarracino/tools/vcflib-b6f022c/vcfwave VCFWAVE_OPTS='-p 0,19,39,3,39,3'
PAFCHECK=/gnu/store/1lcgk7cf1s53gbd1m27qfxrd74dljgfz-pafcheck-github-0.1.0-6aad6af/bin/pafcheck
F=/scratch/guarracino/tmp/impg-paper/fig3-32933b8/in; FIG=/scratch/guarracino/tmp/impg-paper/fig3-32933b8/chrV
P=chrV.fa.gz.d43b9fa.11fba48.719d4a5.smooth.final; REFP=S288C#0#chrV; WA=80768; WB=251170
W=/scratch/guarracino/tmp/impg-paper/pafchainer-bridges
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $W; cd $W
log "start: host $(hostname), $(impg --version), $(cat $IMPGDIR/BUILD.txt), pafchainer $PCH, scripts $S ($(cat $S/COMMIT)), threads $T"
printf '%s  %s\n' 0697a49b18a2063053b81a545f5c1651 $F/chrV.fa.gz 86271bb2804fef89cf8f38ab24ca0a7d $F/$P.gfa cbe6161996d1256b20db0900e76e017c $F/$P.S288C.vcf | md5sum -c
zcat $F/chrV.fa.gz > chrV.fa
check() { local rc=0; $PAFCHECK -q $F/chrV.fa.gz -p $1 -e report > $1.pafcheck.log 2>&1 || rc=$?
  echo -e "$1\t$(wc -l < $1)\t$rc\t$(awk '/Error at line/ {n++} END {print n + 0}' $1.pafcheck.log)" >> pafcheck.tsv; log "pafcheck $1: exit $rc"; return $rc; }
best() { sort -t$'\t' -k1,1 -k6,6 $1 | awk -F'\t' '{k = $1 FS $6; if (k != pk) {if (NR > 1) print b; pk = k; m = -1} if ($4 - $3 > m) {m = $4 - $3; b = $0}} END {print b}'; }
: > pafcheck.tsv
[ -s align/alignments.paf ] || impg align --sequence-files $F/chrV.fa.gz --format paf -o align --temp-dir $W -t $T > align.log 2>&1
cp align/alignments.paf default.paf; check default.paf
python3 -I $G/60-paf-chain-tags.py default.paf 1000 10000 > tagged.paf 2> tags.log; check tagged.paf
rm -f tagged.paf.cidx; /gnu/store/310psr9h9kzzd4lbssxrzjg53zhqjxrq-time-1.9/bin/time -f '%e\t%U\t%M' -o pafchainer.time $PCH -p tagged.paf -q chrV.fa -t chrV.fa --threads $T -v 1 -o chained.paf 2> pafchainer.log
log "pafchainer wall/user/RSS: $(tr '\t' ' ' < pafchainer.time)"; check chained.paf
best default.paf > bestraw.paf; check bestraw.paf
best chained.paf > best.paf; check best.paf
: > validate.tsv; for k in default chained bestraw best; do python3 -I $G/61-paf-validate.py chrV.fa $k.paf $k >> validate.tsv; done
: > loops.tsv; : > rows.tsv
for k in default chained bestraw best wfmash; do
  D=$W/$k; mkdir -p $D
  if [ ! -s $D/impg.gfa ]; then
    if [ $k = wfmash ]; then LD_LIBRARY_PATH=/tmp/impg-paper/wfmash-libs impg graph --sequence-files $F/chrV.fa.gz -g $D/impg.gfa --temp-dir $D --aligner wfmash --deterministic -t $T > $D/graph.log 2>&1
    else impg graph -a $W/$k.paf --no-filter --sequence-files $F/chrV.fa.gz -g $D/impg.gfa --temp-dir $D --deterministic -t $T > $D/graph.log 2>&1; fi
  fi
  python3 -I $G/64-gfa-loops.py $D/impg.gfa $k >> loops.tsv
  python3 -I $G/68-gfa-missing-links.py $D/impg.gfa $D/impg.linked.gfa 2> $D/links.log   # impg 32933b8 can omit a self link a path uses
  python3 -I $S/yeast235/gfa_check.py $D/impg.gfa $F/chrV.fa.gz > $D/gfa.check.tsv 2> $D/gfa.check.log
  python3 -I $IC/bridges.py $D/impg.gfa $REFP 5000 1 600000 > $D/bridges.all.tsv 2> $D/bridges.all.log
  python3 -I $IC/bridges.py $D/impg.gfa $REFP 5000 $WA $WB > $D/bridges.win.tsv 2> $D/bridges.win.log
  [ -s $D/impg.vcf ] || impg gfa2vcf -g $D/impg.linked.gfa -r $REFP -o $D/impg.vcf -t $T > $D/gfa2vcf.log 2>&1
  python3 -I $IC/sitewin.py $WA $WB $D/impg.vcf > $D/sitewin.tsv
  maxspan=$(awk -F'\t' 'NR > 1 && $6 > m {m = $6} END {print m + 0}' $D/bridges.all.tsv)
  md5=$(md5sum < $D/impg.gfa | cut -c1-12)
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $k $md5 "$(awk '{print $2}' $D/links.log | tail -1)" "$(tail -1 $D/gfa.check.tsv | cut -f2,3,8,9)" "$(awk '{print $1}' $D/bridges.all.log)" \
    "$(awk -F'\t' 'NR > 1 && $6 > 50000' $D/bridges.all.tsv | wc -l)" $maxspan "$(awk '{print $1}' $D/bridges.win.log)	$(tail -1 $D/sitewin.tsv | cut -f2-5)" >> rows.tsv
  log "$k: $(tail -1 rows.tsv)"
done
# strict comparison: default is the fig3-32933b8 graph when md5 matches (its strict.tsv, octopus07, is reused); the others run 2 at a time
[ "$(md5sum < default/impg.gfa | cut -c1-12)" = "$(md5sum < $FIG/impg.gfa | cut -c1-12)" ] && cp $FIG/strict/strict.tsv default/strict.tsv
n=0
for k in default chained bestraw best wfmash; do
  [ -s $k/strict.tsv ] && continue
  (cd $k && bash $IC/strict-compare.sh impg.vcf impg.linked.gfa $F/$P.S288C.vcf $F/$P.gfa $F/chrV.fa.gz $REFP strict > strict.log 2>&1 && cp strict/strict.tsv strict.tsv) &
  n=$((n + 1)); [ $((n % 2)) -eq 0 ] && wait
done
wait
for k in default chained bestraw best wfmash; do [ -s $k/strict.tsv ] || { log "$k: no strict.tsv"; exit 1; }; done
{ printf 'graph\tgfa_md5\tmissing_links_added\tnodes\tnode_bp\tpaths_equal\tpaths_differ\tbridges\tbridges_span_gt_50kb\tbridge_max_span\tbridges_window\tvcf_records\tlv0\tlv0_max_ref\tlv0_max_pos\tstrict_shared_of_pggb\tti_recall\tti_precision\tpi_recall\tpi_precision\n'
  while IFS=$'\t' read -r k rest; do
    s=$(awk -F'\t' '$1 == "strict" && $2 == "all" {print $9}' $k/strict.tsv)
    ti=$(awk -F'\t' '$1 == "ti" && $2 == "all" {print $8 "\t" $7}' $k/strict.tsv); pi=$(awk -F'\t' '$1 == "pi" && $2 == "all" {print $8 "\t" $7}' $k/strict.tsv)
    printf '%s\t%s\t%s\t%s\t%s\n' $k "$rest" $s "$ti" "$pi"
  done < rows.tsv; } > bridges.summary.tsv
cat pafcheck.tsv bridges.summary.tsv >&2
log "end"; echo 0 > run.done
