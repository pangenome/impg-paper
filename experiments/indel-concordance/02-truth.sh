#!/usr/bin/env bash
# Independent variant calls: every haplotype's chrV contigs aligned to S288C#0#chrV with minimap2 -x asm20 (neither
# graph pipeline uses minimap2: impg uses FastGA, PGGB wfmash), turned into SNVs and indels by cs2vcf.py, left-aligned
# with bcftools norm. Usage: 02-truth.sh   (on octopus02, after 01-normalize.sh)
set -euxo pipefail
export TZ=MST7   # MST (UTC-7), the time zone of the laptop; octopus lacks the tzdata zone files
D=${D:-/scratch/guarracino/tmp/impg-paper/indels}; X=$(dirname "$(readlink -f "$0")")
TOOLS=${TOOLS:-/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin}; export PATH=$TOOLS:$PATH
REFP=${REFP:-S288C#0#chrV}   # reference path of both VCFs
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
O=$D/truth; mkdir -p "$O"; cd "$O"
log "start 02-truth: minimap2 $(minimap2 --version), reference $D/norm/ref.fa"
cut -f1 "$D/in/chrV.fa.gz.fai" | cut -d'#' -f1,2 | grep -vxF "${REFP%#*}" | sort -u > haplotypes.txt
log "$(wc -l < haplotypes.txt) haplotypes: $(paste -sd' ' haplotypes.txt)"
one() {
  set -euxo pipefail
  h=$1
  cut -f1 "$D/in/chrV.fa.gz.fai" | awk -v h="$h#" 'index($1, h) == 1' > "$h.contigs"
  samtools faidx "$D/in/chrV.fa.gz" -r "$h.contigs" > "$h.fa"
  minimap2 -cx asm20 --cs --secondary=no -t 4 "$D/norm/ref.fa" "$h.fa" > "$h.paf" 2> "$h.mm2.log"
  python3 -I "$X/cs2vcf.py" "$D/norm/ref.fa" "$h.paf" "$h" "$h.raw" > "$h.cs2vcf.txt"
  bcftools norm -c e -f "$D/norm/ref.fa" "$h.raw.vcf" -Ou 2> "$h.norm.log" | bcftools sort -Ov -o "$h.vcf"
}
export -f one log; export D X
xargs -P 11 -I{} bash -c 'one {}' < haplotypes.txt
for h in $(cat haplotypes.txt); do cat "$h.cs2vcf.txt"; log "$h: $(tail -1 "$h.norm.log")"; done | tee summary.txt
log "end 02-truth"
