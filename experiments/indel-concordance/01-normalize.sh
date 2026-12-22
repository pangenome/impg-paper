#!/usr/bin/env bash
# Normalize the impg (povu) and PGGB (vg deconstruct) chrV VCFs of yeast12nd at three levels and compare them by type.
# Usage: 01-normalize.sh   (on octopus02; inputs copied from lambda01 to $D/in by 00-fetch.sh)
# split: bcftools norm -m -any, as yeast235/06-graph.sh did (the 2026-12-12 vcf_compare.tsv).
# trim: + -f REF: trims shared bases and left-aligns indels.
# strict: vcfwave -p 0,19,39,3,39,3 (WFA realignment of every ALT to REF, complex alleles split into SNVs and indels), then bcftools norm
#   -f REF -m -any; PGGB keeps only top-level records (LV=0), whose alleles hold the whole haplotype, as PGGB itself
#   does before vcfwave; impg (povu bf2630b) writes only innermost sites, all kept; with povu#37 impg keeps LV=0 too.
# (vcfwave on all PGGB levels is not run: parent records repeat their children and vcfwave wrote 400 MB before we stopped it.)
set -euxo pipefail
export TZ=MST7   # MST (UTC-7), the time zone of the laptop; octopus lacks the tzdata zone files
D=${D:-/scratch/guarracino/tmp/impg-paper/indels}; X=$(dirname "$(readlink -f "$0")")
TOOLS=${TOOLS:-/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin}; export PATH=$TOOLS:$PATH
REFP=${REFP:-S288C#0#chrV}   # reference path of both VCFs
T=${T:-24}
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
N=$D/norm; mkdir -p "$N"; cd "$N"
# vcfwave options, the same for both tools; one gap piece (no cheap second gap extension), chosen by the PGGB-recall rule
# (README, 2026-12-12); VCFWAVE_OPTS='' gives the vcfwave defaults (0,19,39,3,81,1)
VCFWAVE_OPTS=${VCFWAVE_OPTS--p 0,19,39,3,39,3}
# vcfwave of vcflib b6f022c (2026-11-24), built by 11-build-vcflib.sh: -t parallelizes across records (fb0c96d) and AT is
# indexed by allele (ba9e12e); the guix profile vcfwave is vcflib b118a9b (2026-03-20)
VCFWAVE=${VCFWAVE:-/scratch/guarracino/tmp/impg-paper/indels/bin/vcflib-b6f022c/build/vcfwave}
[ -x "$VCFWAVE" ] || { echo "vcfwave not found: $VCFWAVE (set VCFWAVE or run 11-build-vcflib.sh)" >&2; exit 1; }
log "start 01-normalize: VCFWAVE_OPTS='$VCFWAVE_OPTS', D=$D, bcftools $(bcftools --version | head -1), vcfwave $VCFWAVE (md5 $(md5sum < "$VCFWAVE" | cut -c1-12))"
samtools faidx "$D/in/chrV.fa.gz" "$REFP" > ref.fa; samtools faidx ref.fa
cp "$D/in/impg.vcf" impg.raw.vcf; cp "$D"/in/*.final.S288C.vcf pggb.raw.vcf
# STRICT_POP: lv0 keeps the LV=0 records (bcftools view -i 'INFO/LV=0'); vcfbub runs vcfbub $VCFBUB_OPTS (default -l 0 -a 10000:
# LV=0 records, an LV=0 site with an allele over 10 kb replaced by its children, as PGGB does for its decomposed VCF) on both
# tools; the output keeps the name *.lv0.raw.vcf in both modes
STRICT_POP=${STRICT_POP:-lv0}; VCFBUB=${VCFBUB:-/moosefs/guarracino/git/vcfbub/target/release/vcfbub}; VCFBUB_OPTS=${VCFBUB_OPTS:--l 0 -a 10000}
top() { case $STRICT_POP in lv0) bcftools view -i 'INFO/LV=0' "$1" -Ov -o "$2" ;; vcfbub) "$VCFBUB" $VCFBUB_OPTS -i "$1" > "$2" ;; *) log "STRICT_POP '$STRICT_POP' is not lv0 or vcfbub"; exit 1 ;; esac; }
log "strict top level: STRICT_POP=$STRICT_POP$([ "$STRICT_POP" = vcfbub ] && echo ", $VCFBUB ($("$VCFBUB" -V), md5 $(md5sum < "$VCFBUB" | cut -c1-12)) $VCFBUB_OPTS")"
top pggb.raw.vcf pggb.lv0.raw.vcf
# povu with enclosing sites (pangenome/povu#37, PS tag in the header) writes parents too: strict keeps its top level as for PGGB
IMPG_STRICT_IN=impg.raw.vcf
if grep -q '^##INFO=<ID=PS,' impg.raw.vcf; then
  top impg.raw.vcf impg.lv0.raw.vcf; IMPG_STRICT_IN=impg.lv0.raw.vcf
fi
log "impg strict input: $IMPG_STRICT_IN ($(grep -vc '^#' $IMPG_STRICT_IN) records)"
for v in impg pggb pggb.lv0; do
  log "$v: $(grep -vc '^#' $v.raw.vcf) records"
  # every REF must match the reference: -c w lists each mismatch (and duplicate or REF-equal ALTs) as a warning
  bcftools norm -c w -f ref.fa $v.raw.vcf -Ov -o /dev/null 2> $v.refcheck.log
  log "$v REF check: $(awk '/REF_MISMATCH|mismatch/ {n++} END {print n + 0}' $v.refcheck.log) REF mismatches; other warnings: $(awk '!/REF_MISMATCH|mismatch|^Lines/' $v.refcheck.log | cut -c1-60 | sort | uniq -c | head -20)"
  grep -q 'REF_MISMATCH\|mismatch' $v.refcheck.log && { log "$v: REF mismatches, see $N/$v.refcheck.log"; exit 1; }
  bcftools norm -m -any $v.raw.vcf -Ov -o $v.split.vcf 2> $v.split.log
  bcftools norm -c w -f ref.fa -m -any $v.raw.vcf -Ou 2> $v.trim.log | bcftools sort -Ov -o $v.trim.vcf
  ls=(split trim)
  if [ $v != pggb ]; then
    in=$v.raw.vcf; [ $v = impg ] && in=$IMPG_STRICT_IN
    MALLOC_ARENA_MAX=1 "$VCFWAVE" -t $T --quiet $VCFWAVE_OPTS $in > $v.wave.vcf 2> $v.wave.log
    bcftools norm -c w -f ref.fa -m -any $v.wave.vcf -Ou 2> $v.strict.log | bcftools sort -Ov -o $v.strict.vcf
    ls+=(strict)
  fi
  for l in "${ls[@]}"; do log "$v $l: $(grep -vc '^#' $v.$l.vcf) records; $(tail -1 $v.$l.log 2>/dev/null)"; done
done
for l in split trim strict; do
  p=pggb; [ $l = strict ] && p=pggb.lv0
  log "compare $l: impg.$l vs $p.$l"
  python3 -I "$X/compare.py" impg.$l.vcf $p.$l.vcf cmp.$l
done
python3 -I "$X/../yeast235/vcf_compare.py" impg.split.vcf pggb.split.vcf > cmp.split.vcf_compare.tsv
log "end 01-normalize"
