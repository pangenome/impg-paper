#!/usr/bin/env bash
# Step 1: make the quick-check subsets yeast12 and yeast12-cer from the paper input scrap135-outgroups.fa (01b-scrap135.sh),
# by haplotype name, so that the paper run is the same pipeline on scrap135-outgroups.
# yeast12 (user 2026-12-10), 12 haplotypes:
#   S. cerevisiae S288C#0 (11 CUP1 copies), ABA#0, AIC#0 (1 and 6 CUP1 copies), CIH#1 and CIH#2 (both haplotypes of CIH),
#   AIS#1 and AIS#2 (MC9, ScRAP HP1 and HP2; HP2 carries chrVI and most of chrVII from S. kudriavzevii, the positive
#   control of the introgression analysis);
#   outgroups S. kudriavzevii CR85#0, IFO1802#0, ZP591#0 and S. paradoxus CBS432#0, YPS138#0 (outgroups.accessions.tsv).
# yeast12-cer, the SYNG input: the 7 S. cerevisiae haplotypes of yeast12, because SYNG with default parameters does not
# reach sequences at 87% identity (S. paradoxus; user 2026-12-08). Aligners use all of yeast12.
# The paper run uses the same names: scrap135-outgroups (aligners) and scrap135-outgroups-cer = scrap135.fa (SYNG).
# SUB.species.tsv (haplotype, species, from the manifests of 01b-scrap135.sh) tells the analyses which haplotypes are
# S. cerevisiae (introgression queries) and which are outgroups.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
IN=$ROOT/input
SRC=$IN/scrap135-outgroups.fa
log "start 01-input: source $SRC ($(cut -d' ' -f1 "$SRC.sha256")), $(wc -l < "$SRC.fai") contigs, $(awk '{s+=$2} END{print s}' "$SRC.fai") bp"
CER="S288C#0 ABA#0 AIC#0 CIH#1 CIH#2 AIS#1 AIS#2"
OUTGROUPS="CR85#0 IFO1802#0 ZP591#0 CBS432#0 YPS138#0"
subset() {  # NAME HAPLOTYPES...
  local name=$1; shift
  printf '%s\n' "$@" > "$IN/$name.haplotypes.txt"
  awk -F'\t' 'NR==FNR {keep[$1]; next} {split($1, f, "#"); if ((f[1] "#" f[2]) in keep) print $1}' "$IN/$name.haplotypes.txt" "$SRC.fai" > "$IN/$name.contigs.txt"
  local found
  found=$(cut -d'#' -f1,2 "$IN/$name.contigs.txt" | sort -u | wc -l)
  [ "$found" -eq "$#" ] || { log "$name: $# haplotypes asked, $found found in $SRC"; exit 1; }
  samtools faidx "$SRC" -r "$IN/$name.contigs.txt" > "$IN/$name.fa"
  samtools faidx "$IN/$name.fa"
  sha256sum "$IN/$name.fa" | tee "$IN/$name.fa.sha256"
  log "$name: $(paste -sd, "$IN/$name.haplotypes.txt"), $(wc -l < "$IN/$name.fa.fai") contigs, $(awk '{s+=$2} END{print s}' "$IN/$name.fa.fai") bp"
  cut -f1 "$IN/$name.fa.fai" | cut -d'#' -f1,2 | uniq -c | awk '{print "  " $2 "\t" $1 " contigs"}' >&2
}
species() {  # NAME: haplotype and species of every haplotype of NAME.fa, from the manifests
  cut -f1 "$IN/$1.fa.fai" | cut -d'#' -f1,2 | uniq | awk -F'\t' 'NR==FNR {if (FNR > 1) sp[$1 "#" $2] = $3; next} {if (!($1 in sp)) {print "no species for " $1 > "/dev/stderr"; exit 1} print $1 "\t" sp[$1]}' \
    <(cat "$IN/scrap135.manifest.tsv" "$IN/outgroups.manifest.tsv") - > "$IN/$1.species.tsv"
  log "$1 species: $(cut -f2 "$IN/$1.species.tsv" | sort | uniq -c | awk '{n=$1; $1=""; printf "%s%s %d", (NR>1?", ":""), substr($0,2), n}')"
}
subset yeast12 $CER $OUTGROUPS
subset yeast12-cer $CER
ln -sf scrap135.fa "$IN/scrap135-outgroups-cer.fa"
ln -sf scrap135.fa.fai "$IN/scrap135-outgroups-cer.fa.fai"
for name in yeast12 yeast12-cer scrap135-outgroups scrap135-outgroups-cer; do species $name; done
[ "$(awk -F'\t' '$2 != "Saccharomyces cerevisiae"' "$IN/yeast12-cer.species.tsv" "$IN/scrap135-outgroups-cer.species.tsv" | wc -l)" -eq 0 ]
log "end 01-input"
