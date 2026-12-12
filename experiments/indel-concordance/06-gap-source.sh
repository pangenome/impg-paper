#!/usr/bin/env bash
# Source of impg's gap pairs: rebuild the chrV graph from the impg align PAF (FastGA), once with the default engine
# (pggb: seqwish then smoothing, must equal the lambda01 impg.gfa byte for byte) and once with --gfa-engine seqwish (no
# smoothing), write the seqwish graph's VCF with impg gfa2vcf, normalize it as 01-normalize.sh strict, and look for each
# gap-pair indel in the FastGA CIGARs and in the seqwish VCF (gapsource.py).
# Usage: [POVU_DRIVER=...] 06-gap-source.sh   (on octopus02, after 04-classify.sh; impg 14b4840 binaries from lambda01 patched to the guix
# glibc 2.41 in $D/bin/impg14, as octopus02 has glibc 2.28)
set -euxo pipefail
export TZ=MST7   # MST (UTC-7), the time zone of the laptop; octopus lacks the tzdata zone files
D=${D:-/scratch/guarracino/tmp/impg-paper/indels}; X=$(dirname "$(readlink -f "$0")")
export PATH=$D/bin/impg14:/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
G=$D/gap; mkdir -p "$G"; cd "$G"
log "start 06-gap-source: $(impg --version)"
rm -rf aln; impg align --sequence-files "$D/in/chrV.fa.gz" --format paf -o aln --temp-dir "$G" -t 24 > align.log 2>&1
log "PAF: $(wc -l < aln/alignments.paf) records"
for e in pggb seqwish; do
  impg graph --sequence-files "$D/in/chrV.fa.gz" -a aln/alignments.paf --gfa-engine $e -g $e.gfa --temp-dir "$G" --deterministic -t 24 > graph.$e.log 2>&1
  log "$e graph: $(awk '$1 == "S" {n++; L += length($3)} END {print n " nodes, " L " bp"}' $e.gfa)"
done
cmp pggb.gfa "$D/in/impg.gfa" || { log "pggb.gfa differs from the lambda01 impg.gfa: this PAF is not the graph's input"; exit 1; }
log "pggb.gfa equals the lambda01 impg.gfa"
# POVU_DRIVER: the povu-rs driver of 05-povu-repro.sh built on pangenome/povu#37, so that haplotypes that go around a
# site are not missing in the seqwish VCF (povu bf2630b writes them as '.'); its top-level records (LV=0) are kept
if [ -n "${POVU_DRIVER:-}" ]; then
  echo 'S288C#0#chrV' > refs.txt
  "$POVU_DRIVER" seqwish.gfa refs.txt > seqwish.all.vcf 2> gfa2vcf.log
  bcftools view -i 'INFO/LV=0' seqwish.all.vcf -Ov -o seqwish.vcf
else
  impg gfa2vcf -g seqwish.gfa -r 'S288C#0#chrV' -o seqwish.vcf -t 24 > gfa2vcf.log 2>&1
fi
vcfwave -t 24 --quiet seqwish.vcf > seqwish.wave.vcf 2> seqwish.wave.log
bcftools norm -c w -f "$D/norm/ref.fa" -m -any seqwish.wave.vcf -Ou 2> seqwish.strict.log | bcftools sort -Ov -o seqwish.strict.vcf
log "seqwish VCF: $(grep -vc '^#' seqwish.vcf) records, strict $(grep -vc '^#' seqwish.strict.vcf)"
PH=$(grep '^P' seqwish.gfa | cut -f2 | awk -F'#' '{p[$1] = p[$1] (p[$1] ? "," : "") $1 "#" $2} END {for (s in p) printf "%s=%s;", s, p[s]}')
rm -rf hap; mkdir -p hap; python3 -I "$X/hapvcf.py" seqwish.strict.vcf "$PH" hap/impg > hap/hapcounts.tsv
python3 -I "$X/gfacov.py" seqwish.gfa 'S288C#0#chrV' 1000 cov > cov.tsv
python3 -I "$X/gapsource.py" "$D/cls/impg_only.tsv" "$D/hap" hap cov aln/alignments.paf 'S288C#0#chrV' seqwish.strict.vcf "$PH" > gapsource.tsv
cat cov.tsv gapsource.tsv >&2
log "end 06-gap-source"
