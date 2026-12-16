#!/usr/bin/env bash
# Ground-truth test of the POA scores: simulate haplotypes of S288C chrV with known SNVs and indels (sim.py), build the
# impg graph (FastGA PAF from impg align, pggb engine, as experiments/poa-scores/run.sh) with each POA scoring, write the
# VCF with povu b9ac5d6 (the driver of experiments/poa-scores/vcf-povu.sh), normalize as 01-normalize.sh (LV=0,
# vcfwave -p 0,19,39,3,39,3, bcftools norm -f -m -any), call minimap2 -x asm20 as 02-truth.sh, and score every call set
# against the simulated truth with rtg vcfeval per haplotype (score.py) and by rebuilding each haplotype from its calls.
# Usage: [T=threads] run.sh   (on octopus02; scripts in $R/scripts, a git archive of experiments/indel-sim and indel-concordance)
set -euxo pipefail
export TZ=CET-1   # CET (UTC+1), the laptop's zone; octopus lacks tzdata
R=/scratch/guarracino/tmp/impg-paper/indel-sim; X=$R/scripts/indel-sim; IC=$R/scripts/indel-concordance
IMPG=/moosefs/guarracino/tools/impg-main-5d53894
POVU=/scratch/guarracino/tmp/impg-paper/indels/poa-scores/povu-b9ac5d6/t/target/release/t
VCFWAVE=/scratch/guarracino/tmp/impg-paper/indels/bin/vcflib-b6f022c/build/vcfwave
export PATH=$IMPG:/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH
SRC=/scratch/guarracino/tmp/impg-paper/indels/in/chrV.fa.gz; REFP='S288C#0#chrV'; SEED=20261216; T=${T:-48}
SETS="5,4,6,2,24,1 2,4,6,2,24,1 2,4,6,2,26,1"
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
cd $R
log "start run.sh: host $(hostname), impg $(cat $IMPG/BUILD.txt), povu driver $POVU, vcfwave $VCFWAVE, scripts $(cat $R/scripts/COMMIT), seed $SEED, settings $SETS, threads $T"
# 1. simulation and its truth, normalized like the calls (bcftools norm -f -m -any)
samtools faidx $SRC $REFP > ref.fa; samtools faidx ref.fa
rm -rf sim truth; python3 -I $X/sim.py ref.fa $REFP $SEED sim > sim.tsv 2> sim.log
cat sim.log sim.tsv >&2
bgzip -c sim/haps.fa > haps.fa.gz; samtools faidx haps.fa.gz
tail -n +2 sim.tsv | cut -f1 | sed 's/$/#0/' > haplotypes.txt
mkdir -p truth
for h in $(cat haplotypes.txt); do
  bcftools norm -c e -f ref.fa -m -any sim/truth/${h%#0}.vcf 2> truth/$h.norm.log | bcftools sort -Ov -o truth/$h.vcf 2> /dev/null
  log "truth $h: $(grep -vc '^#' sim/truth/${h%#0}.vcf) simulated, $(grep -vc '^#' truth/$h.vcf) normalized; $(tail -1 truth/$h.norm.log)"
  # vcfeval baseline and the consensus control use the records as simulated: left-aligning can make them overlap
  mkdir -p truth/raw; bcftools sort sim/truth/${h%#0}.vcf -Ov -o truth/raw/$h.vcf 2> /dev/null
  bgzip -c truth/raw/$h.vcf > truth/$h.raw.vcf.gz; tabix -f -p vcf truth/$h.raw.vcf.gz
done
rm -rf ref.sdf; rtg format -o ref.sdf ref.fa > ref.sdf.log
# 2. alignments, once for all settings (FastGA through impg align, as experiments/poa-scores/prep.sh)
rm -rf aln; impg align --sequence-files haps.fa.gz --format paf -o aln --temp-dir $R -t $T > align.log 2>&1
log "FastGA PAF: $(wc -l < aln/alignments.paf) records"
# 3. graphs and VCFs, one per setting
norm() {  # RAW.vcf OUTDIR: LV=0 if povu wrote enclosing sites, vcfwave, bcftools norm, one haploid VCF per haplotype
  set -euxo pipefail
  local v=$1 o=$2 in=$1
  if grep -q '^##INFO=<ID=PS,' $v; then bcftools view -i 'INFO/LV=0' $v -Ov -o $o/lv0.vcf; in=$o/lv0.vcf; fi
  $VCFWAVE -t 16 --quiet -p 0,19,39,3,39,3 $in > $o/wave.vcf 2> $o/wave.log
  bcftools norm -c w -f ref.fa -m -any $o/wave.vcf -Ou 2> $o/strict.log | bcftools sort -Ov -o $o/strict.vcf 2> /dev/null
  log "$o: raw $(grep -vc '^#' $v), input of vcfwave $(grep -vc '^#' $in), strict $(grep -vc '^#' $o/strict.vcf) records; $(tail -1 $o/strict.log)"
  local ph=$(grep '^P' $o/impg.gfa | cut -f2 | awk -F'#' '{p[$1] = p[$1] (p[$1] ? "," : "") $1 "#" $2} END {for (s in p) printf "%s=%s;", s, p[s]}')
  python3 -I $IC/hapvcf.py $o/strict.vcf "$ph" $o/hap > $o/hapcounts.tsv
  cat $o/hapcounts.tsv >&2
}
graph() {
  set -euxo pipefail
  local S=$1 G=$R/graphs/${1//,/_}; rm -rf $G; mkdir -p $G
  local t0=$(date +%s)
  impg graph --sequence-files $R/haps.fa.gz -a $R/aln/alignments.paf --gfa-engine pggb --poa-scoring $S -g $G/impg.gfa \
    --temp-dir $G --deterministic -t 16 > $G/graph.log 2>&1
  read -r nodes bp < <(awk '$1 == "S" {n++; L += length($3)} END {print n, L}' $G/impg.gfa)
  printf '%s\t%s\t%s\t%s\t%s\n' $S $(( $(date +%s) - t0 )) $nodes $bp $(md5sum < $G/impg.gfa | cut -c1-8) > $G/graph.tsv
  log "graph $S: $(cat $G/graph.tsv)"
  $POVU $G/impg.gfa $REFP > $G/impg.raw.vcf 2> $G/gfa2vcf.log
  norm $G/impg.raw.vcf $G
}
export -f norm graph log; export R IC REFP VCFWAVE POVU
pids=""; for S in $SETS; do graph $S > $R/graph.${S//,/_}.log 2>&1 & pids="$pids $!"; done
for p in $pids; do wait $p; done
# 4. minimap2 -x asm20 calls (as experiments/indel-concordance/02-truth.sh): only positions covered by one alignment
mkdir -p mm2/hap
mm2() {
  set -euxo pipefail
  local h=$1
  samtools faidx $R/haps.fa.gz "$h#chrV" > $R/mm2/$h.fa
  minimap2 -cx asm20 --cs --secondary=no -t 4 $R/ref.fa $R/mm2/$h.fa > $R/mm2/$h.paf 2> $R/mm2/$h.mm2.log
  python3 -I $IC/cs2vcf.py $R/ref.fa $R/mm2/$h.paf $h $R/mm2/$h.raw > $R/mm2/$h.cs2vcf.txt
  bcftools norm -c e -f $R/ref.fa $R/mm2/$h.raw.vcf -Ou 2> $R/mm2/$h.norm.log | bcftools sort -Ov -o $R/mm2/hap/$h.vcf 2> /dev/null
}
export -f mm2
xargs -P 11 -I{} bash -c 'mm2 {}' < haplotypes.txt
cat mm2/*.cs2vcf.txt >&2
# 5. scores: vcfeval per haplotype on the whole chromosome (no BED), and each haplotype rebuilt from its calls
TOOLS="$(for S in $SETS; do echo -n "impg_${S//,/_}:graphs/${S//,/_}/hap "; done)minimap2_asm20:mm2/hap truth:truth/raw"
ev() {
  set -euxo pipefail
  local name=$1 dir=$2 h=$3 v=$R/eval/$1/$3
  mkdir -p $R/eval/$1; rm -rf $v
  if [ -s $R/$dir/$h.vcf ]; then bcftools sort $R/$dir/$h.vcf -Oz -o $v.calls.vcf.gz 2> /dev/null; else bcftools view -h $R/truth/$h.vcf -Oz -o $v.calls.vcf.gz; log "$name $h: no calls"; fi
  tabix -f -p vcf $v.calls.vcf.gz
  rtg vcfeval -b $R/truth/$h.raw.vcf.gz -c $v.calls.vcf.gz -t $R/ref.sdf --squash-ploidy --ref-overlap --all-records -T 2 -o $v > $v.log 2>&1
  # haplotype rebuilt from the calls vs the simulated haplotype: edit distance = NM of the primary minimap2 alignments plus
  # the bp of either sequence outside them
  bcftools consensus -f $R/ref.fa $v.calls.vcf.gz 2> $v.cons.log | sed "1s/.*/>cons/" > $v.cons.fa
  samtools faidx $R/haps.fa.gz "$h#chrV" > $v.true.fa
  minimap2 -cx asm20 --secondary=no -t 2 $v.true.fa $v.cons.fa 2> /dev/null > $v.cons.paf
  awk -v n=$name -v h=$h -v w=$(grep -ci 'overlap\|skip' $v.cons.log) 'BEGIN {OFS = "\t"} $0 ~ /tp:A:P/ {for (i = 13; i <= NF; i++) if ($i ~ /^NM:i:/) nm += substr($i, 6); q += $4 - $3; t += $9 - $8; ql = $2; tl = $7}
    END {print n, h, ql, tl, nm, ql - q, tl - t, nm + ql - q + tl - t, w}' $v.cons.paf > $v.cons.tsv
}
export -f ev
for tl in $TOOLS; do for h in $(cat haplotypes.txt); do echo "${tl%%:*} ${tl#*:} $h"; done; done | xargs -P 24 -L 1 bash -c 'ev $0 $1 $2'
mkdir -p results
{ printf 'tool\thaplotype\tcons_bp\ttrue_bp\tnm\tcons_unaligned\ttrue_unaligned\tedit_distance\toverlap_warnings\n'; cat eval/*/*.cons.tsv; } > results/consensus.tsv
first=1; for tl in $TOOLS; do
  python3 -I $X/score.py ${tl%%:*} truth ${tl#*:} eval/${tl%%:*} $(cat haplotypes.txt) | tail -n +$first; first=2
done > results/scores.tsv
{ printf 'scores\twall_s\tnodes\tbp\tgfa_md5\n'; cat graphs/*/graph.tsv; } > results/graphs.tsv
cp sim.tsv results/sim.tsv
log "vcfeval regions too complex or skipped: $(awk 'tolower($0) ~ /too complex|skipped/ {c[FILENAME]++} END {for (f in c) printf "%s %d; ", f, c[f]; if (!length(c)) printf "none"}' eval/*/*#0.log)"
column -t results/scores.tsv >&2; column -t results/consensus.tsv >&2; cat results/graphs.tsv >&2
log "end run.sh"
