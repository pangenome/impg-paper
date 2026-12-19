#!/usr/bin/env bash
# Recall and precision of one impg VCF against minimap2 in S288C chrV 380-500 kb, per haplotype, as 01-normalize.sh and 03-hapeval.sh
# of strict-compare.sh do on all chrV (LV=0 records, vcfwave, bcftools norm, hapvcf.py, rtg vcfeval ti), restricted to the LV=0
# records that overlap 380,000-500,000 and to the fig3-69a9964 all3.bed of each haplotype inside that window (the same bp for
# every run). MODE: wave (vcfwave with OPTS), or children (an LV=0 record with REF > 10 kb is replaced by its LV=1 records, PS
# = its ES, then vcfwave with OPTS). octopus07. Usage: 44-site108k-eval.sh NAME IMPG.vcf IMPG.gfa MODE "OPTS" THREADS
set -euxo pipefail
N=$1; V=$(readlink -f "$2"); GF=$(readlink -f "$3"); MODE=$4; OPTS=$5; T=$6
W=/scratch/guarracino/tmp/impg-paper/site108k; F=/scratch/guarracino/tmp/impg-paper/fig3-69a9964/chrV/strict
G=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin; export PATH=$G:$PATH; VW=/moosefs/guarracino/tools/vcflib-b6f022c/vcfwave
X=$(dirname "$(readlink -f "$0")"); REFP=S288C#0#chrV; A=380000; B=500000
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
O=$W/eval/$N; rm -rf "$O"; mkdir -p "$O"; cd "$O"
log "start 44 $N: VCF $V (md5 $(md5sum < "$V" | cut -c1-8)), GFA $GF (md5 $(md5sum < "$GF" | cut -c1-8)), mode $MODE, vcfwave options '$OPTS', window $A-$B"
awk -F'\t' -v a=$A -v b=$B -v m=$MODE '
  /^#/ {print; next}
  {lv = ($8 ~ /(^|;)LV=0(;|$)/) ? 0 : -1; match($8, /(^|;)ES=[^;]*/); es = substr($8, RSTART, RLENGTH); sub(/^;?ES=/, "", es)
   match($8, /(^|;)PS=[^;]*/); ps = substr($8, RSTART, RLENGTH); sub(/^;?PS=/, "", ps); e = $2 + length($4) - 1
   if (lv == 0 && $2 <= b && e >= a) {if (m == "children" && length($4) > 10000) {big[es] = 1; print "replaced " $2 " REF " length($4) " site " es > "/dev/stderr"} else print}
   else if (m == "children" && $8 ~ /(^|;)LV=1(;|$)/) kid[NR] = $0 SUBSEP ps}
  END {for (k in kid) {split(kid[k], x, SUBSEP); if (x[2] in big) print x[1]}}' "$V" > in.unsorted.vcf
bcftools sort -Ov -o in.vcf in.unsorted.vcf 2> sort.log
log "input: $(grep -vc '^#' in.vcf) records, largest REF $(awk -F'\t' '!/^#/ {if (length($4) > m) m = length($4)} END {print m}' in.vcf)"
samtools faidx $F/../../in/chrV.fa.gz "$REFP" > ref.fa; samtools faidx ref.fa
$VW -t $T --quiet $OPTS in.vcf > wave.vcf 2> wave.log
log "vcfwave: $(grep -vc '^#' wave.vcf) records, INV=YES kept whole: $(grep -v '^#' wave.vcf | grep -c 'INV=YES' || true)"
bcftools norm -c w -f ref.fa -m -any wave.vcf -Ou 2> norm.log | bcftools sort -Ov -o strict.vcf
PH=$(grep '^P' "$GF" | cut -f2 | awk -F'#' '{p[$1] = p[$1] (p[$1] ? "," : "") $1 "#" $2} END {for (s in p) printf "%s=%s;", s, p[s]}')
python3 -I "$X/hapvcf.py" strict.vcf "$PH" hap > hapcounts.tsv
echo -e "run\thaplotype\twindow\teval_bp\ttruth\ttp\tfn\tfp\trecall\tprecision" > recall.tsv
for h in $(cat $F/hap/haplotypes.txt); do
  awk -v a=$A -v b=$B 'BEGIN {OFS = "\t"} $3 > a && $2 < b {if ($2 < a) $2 = a; if ($3 > b) $3 = b; print}' "$F/hap/bed/$h/all3.bed" > "$h.bed"
  bcftools sort "hap/$h.vcf" -Oz -o "$h.call.vcf.gz" 2> /dev/null; tabix -f -p vcf "$h.call.vcf.gz"
  rtg vcfeval -b "$F/hap/vcf/truth.$h.vcf.gz" -c "$h.call.vcf.gz" -t $F/hap/ref.sdf -e "$h.bed" --squash-ploidy --ref-overlap --all-records -T 4 -o "ev.$h" > "ev.$h.log" 2>&1
  for w in 380000-430000 430000-450000 450000-500000 380000-500000; do
    a=${w%-*}; b=${w#*-}; r=$REFP:$((a + 1))-$b
    bp=$(awk -v a=$a -v b=$b '$3 > a && $2 < b {s += ($3 < b ? $3 : b) - ($2 > a ? $2 : a)} END {print s + 0}' "$h.bed")
    tp=$(bcftools view -H -r $r "ev.$h/tp-baseline.vcf.gz" | awk -v a=$a '$2 > a' | wc -l); fn=$(bcftools view -H -r $r "ev.$h/fn.vcf.gz" | awk -v a=$a '$2 > a' | wc -l)
    tc=$(bcftools view -H -r $r "ev.$h/tp.vcf.gz" | awk -v a=$a '$2 > a' | wc -l); fp=$(bcftools view -H -r $r "ev.$h/fp.vcf.gz" | awk -v a=$a '$2 > a' | wc -l)
    awk -v n=$N -v h=$h -v w=$w -v bp=$bp -v tp=$tp -v fn=$fn -v tc=$tc -v fp=$fp 'BEGIN {printf "%s\t%s\t%s\t%d\t%d\t%d\t%d\t%d\t%s\t%s\n", n, h, w, bp, tp + fn, tp, fn, fp, (tp + fn ? sprintf("%.4f", tp / (tp + fn)) : "NA"), (tc + fp ? sprintf("%.4f", tc / (tc + fp)) : "NA")}' >> recall.tsv
  done
done
column -t recall.tsv >&2
log "end 44 $N"
