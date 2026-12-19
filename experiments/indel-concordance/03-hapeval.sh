#!/usr/bin/env bash
# Haplotype-aware comparison with rtg vcfeval, one haplotype at a time (haploid GT, --squash-ploidy, --ref-overlap):
# pi: PGGB (baseline) vs impg (calls) inside the reference intervals that both graphs align to the haplotype;
# ti and tp: minimap2 (baseline, 02-truth.sh) vs impg and vs PGGB, inside the intervals all three cover;
# tif and tpf: the same, inside the intervals the tool and minimap2 cover. Usage: 03-hapeval.sh   (on octopus02)
set -euxo pipefail
export TZ=MST7   # MST (UTC-7), the time zone of the laptop; octopus lacks the tzdata zone files
D=${D:-/scratch/guarracino/tmp/impg-paper/indels}; X=$(dirname "$(readlink -f "$0")")
TOOLS=${TOOLS:-/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin}; export PATH=$TOOLS:$PATH
REFP=${REFP:-S288C#0#chrV}   # reference path of both VCFs
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
H=$D/hap; mkdir -p "$H"; cd "$H"
log "start 03-hapeval: $(rtg version | head -1)"
# GT phases: povu gives a sample one phase per path, in GFA P-line order; vg deconstruct -H '#' one per haplotype, in
# haplotype order (checked on AIS and CIH: each phase shares the most sites with the same haplotype of impg)
IMPG_PH=$(grep '^P' "$D/in/impg.gfa" | cut -f2 | awk -F'#' '{p[$1] = p[$1] (p[$1] ? "," : "") $1 "#" $2} END {for (s in p) printf "%s=%s;", s, p[s]}')
PGGB_PH=${PGGB_PH:-$(grep '^P' "$(ls "$D"/in/*.final.gfa)" | cut -f2 | cut -d'#' -f1,2 | sort -u | awk -F'#' '{p[$1] = p[$1] (p[$1] ? "," : "") $1 "#" $2} END {for (s in p) printf "%s=%s;", s, p[s]}')}
log "impg phases: $IMPG_PH"; log "PGGB phases: $PGGB_PH"
python3 -I "$X/hapvcf.py" "$D/norm/impg.strict.vcf" "$IMPG_PH" impg | tee impg.hapcounts.tsv
python3 -I "$X/hapvcf.py" "$D/norm/pggb.lv0.strict.vcf" "$PGGB_PH" pggb | tee pggb.hapcounts.tsv
python3 -I "$X/gfacov.py" "$D/in/impg.gfa" "$REFP" 1000 impg.cov | tee impg.cov.tsv
python3 -I "$X/gfacov.py" "$(ls "$D"/in/*.final.gfa)" "$REFP" 1000 pggb.cov | tee pggb.cov.tsv
rm -rf ref.sdf; rtg format -o ref.sdf "$D/norm/ref.fa" > ref.sdf.log
one() {
  set -euxo pipefail
  h=$1
  mkdir -p "bed/$h"
  for t in impg pggb truth; do
    v=$t/$h.vcf; [ $t = truth ] && v=$D/truth/$h.vcf
    bcftools sort "$v" -Oz -o "vcf/$t.$h.vcf.gz" 2> /dev/null; tabix -f -p vcf "vcf/$t.$h.vcf.gz"
  done
  bedtools intersect -a impg.cov/$h.bed -b pggb.cov/$h.bed > "bed/$h/pi.bed"
  bedtools intersect -a "bed/$h/pi.bed" -b "$D/truth/$h.raw.bed" > "bed/$h/all3.bed"
  bedtools intersect -a impg.cov/$h.bed -b "$D/truth/$h.raw.bed" > "bed/$h/ti.bed"
  bedtools intersect -a pggb.cov/$h.bed -b "$D/truth/$h.raw.bed" > "bed/$h/tp.bed"
  for c in "pi pggb impg pi" "ti truth impg all3" "tp truth pggb all3" "tif truth impg ti" "tpf truth pggb tp"; do
    set -- $c
    rm -rf "eval/$1.$h"
    rtg vcfeval -b "vcf/$2.$h.vcf.gz" -c "vcf/$3.$h.vcf.gz" -t ref.sdf -e "bed/$h/$4.bed" --squash-ploidy --ref-overlap \
      --all-records -T 4 -o "eval/$1.$h" > "eval.$1.$h.log" 2>&1
  done
}
export -f one; export D X
mkdir -p vcf eval
# a second path of the reference haplotype (ENA region: S288C chrII) is not evaluated, as in 02-truth.sh; nor a haplotype with
# no base on the reference path in one of the two graphs (MAL1 region: AIC)
awk -F'\t' 'FNR > 1 {c[$1] = c[$1] (FNR == NR ? "" : ",") $2} END {for (h in c) print h "\t" c[h]}' impg.cov.tsv pggb.cov.tsv | sort > cov.both.tsv
awk -F'\t' -v r="${REFP%#*}" '$1 != r && $2 !~ /(^|,)0(,|$)/ {print $1}' cov.both.tsv > haplotypes.txt
log "haplotypes not evaluated (reference, or 0 bp on the reference path in impg,pggb): $(awk -F'\t' -v r="${REFP%#*}" '$1 == r || $2 ~ /(^|,)0(,|$)/ {printf "%s (%s) ", $1, $2}' cov.both.tsv)"
comm -23 haplotypes.txt "$D/truth/haplotypes.txt" | { ! grep .; }   # every evaluated haplotype has minimap2 calls
xargs -P 11 -I{} bash -c 'one {}' < haplotypes.txt
for h in $(cat haplotypes.txt); do for c in pi ti tp tif tpf; do log "$c $h: $(grep -A2 'Threshold' "eval/$c.$h/summary.txt" | tail -1 | tr -s ' ')"; done; done
{ grep -il 'too complex\|skipped' eval.*.log || [ $? -eq 1 ]; } | while read -r f; do log "$f: $(grep -ic 'too complex\|skipped' "$f") regions too complex or skipped"; done
python3 -I "$X/summarize_eval.py" "$H" > eval.summary.tsv
column -t eval.summary.tsv >&2
log "end 03-hapeval"
