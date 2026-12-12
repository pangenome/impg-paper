#!/usr/bin/env bash
# COSIGT inputs of genotype-cosigt (03-cosigt-inputs.sh: S288C#0 reference, assemblies of the other 6 panel haplotypes,
# bwa-mem2 BAMs of the 9 samples; 11-cosigt-truth.sh: the same assemblies plus BBF#1 and BBF#2) as hard links under this
# experiment, with the paths in assemblies.tsv and samples.tsv rewritten, so COSIGT binds only directories of this
# experiment and never writes into genotype-check.
# Usage: 03-cosigt-inputs.sh   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
for d in cosigt-inputs cosigt-inputs-truth; do
  [ ! -e "$W/$d" ] || { log "$W/$d exists, kept"; continue; }
  cp -al "$G/$d" "$W/$d"
  for t in assemblies.tsv samples.tsv; do rm "$W/$d/$t"; sed "s|$G/|$W/|g" "$G/$d/$t" > "$W/$d/$t"; done
  log "$d: $(tail -n +2 "$W/$d/assemblies.tsv" | wc -l) chromosomes, $(tail -n +2 "$W/$d/samples.tsv" | wc -l) samples"
  tail -n +2 "$W/$d/assemblies.tsv" "$W/$d/samples.tsv" | grep -v '^==' | cut -f2 | grep . | while read -r f; do [ -s "$f" ] || { log "missing $f"; exit 1; }; done
done
# cosigt-inputs-truth/samples.tsv points at the BAMs of cosigt-inputs, which COSIGT would not bind: use its own hard links
mkdir -p "$W/cosigt-inputs-truth/bam"
tail -n +2 "$W/cosigt-inputs-truth/samples.tsv" | cut -f2 | while read -r f; do for x in "$f" "$f.bai"; do [ -e "$W/cosigt-inputs-truth/bam/$(basename "$x")" ] || ln "$x" "$W/cosigt-inputs-truth/bam/"; done; done
sed -i "s|$W/cosigt-inputs/bam/|$W/cosigt-inputs-truth/bam/|" "$W/cosigt-inputs-truth/samples.tsv"
cat "$W/cosigt-inputs/samples.tsv" "$W/cosigt-inputs-truth/samples.tsv" >&2
log "end COSIGT inputs"
