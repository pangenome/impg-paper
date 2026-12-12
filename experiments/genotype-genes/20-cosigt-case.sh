#!/usr/bin/env bash
# Reproduce one COSIGT genotype call with its own inputs and containers (COSIGT 4b345e6), keeping the intermediate files
# that Snakemake deletes (temp()): reads in the region (samtools.smk), unmapped reads kept by kfilt (kfilt.smk), bwa-mem2
# to the region contigs (bwa-mem2.smk, -c 500 = max_occ of attempt 1), gfainject onto the region graph (gfainject.smk),
# gafpack --len-scale --weight-queries (gafpack.smk), cosigt with the path matrix, clusters and node mask (cosigt.smk).
# Then cosigt_case.py prints the vectors behind the call. COSIGT is not changed.
# Usage: 20-cosigt-case.sh RUN REGION CHR SAMPLE   (lambda01; RUN = cosigt-runs shard, e.g. complex.geno.1)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
RUN=$1; RG=$2; C=$3; s=$4
R=$W/cosigt-runs/$RUN/results; D=$W/cosigt-case/$RG.$s; mkdir -p "$D"; cd "$D"
CS=$G/cosigt/cosigt_smk/.snakemake/singularity
SAM=$CS/396a7defa7848f99bccc0875e7de0d95.simg; BWA=$CS/4d9857c95df2fc38b7fb5cb19dfa44be.simg; GFI=$CS/1655442057f25b4c19bee3ecfa4e4b76.simg
KF=$CS/ea16c1aa0dc8e67f8909b3262ccac937.simg; GP=$CS/36af7b39399e1547e8f9d9d3f88a9754.simg; CO=$CS/0cf15af56abe0fe13162f167347f4640.simg
ax() { apptainer exec -B "$W" "$@"; }
log "start COSIGT case $RUN $RG $s in $D"
ax "$SAM" bash -c "set -euo pipefail; samtools view -T $W/cosigt-inputs/ref.fa -L $R/bedtools/alignment_bed/$C/$RG/$RG.bed.gz -M -b $W/cosigt-inputs/bam/$s.bam | samtools sort -n -T tmp.m - | samtools fasta - | gzip > mapped.fa.gz" 2> mapped.log
if [ -z "$(zcat "$R/samtools/fasta/$s/unmapped.fasta.gz" | head -c 1)" ]; then printf '' | gzip > unmapped.fa.gz; log "$s has no unmapped reads (kfilt.smk local patch: recruit none)"
else ax "$KF" kfilt filter -I "$R/samtools/fasta/$s/unmapped.fasta.gz" -o unmapped.fa.gz -f fasta -z -i "$R/kfilt/index/$C/$RG/$RG.kfilt.idx" -n 1 -m 0 -t 1 2> kfilt.log; fi
zcat mapped.fa.gz unmapped.fa.gz | ax "$BWA" bwa-mem2 mem -t 1 -p -h 10000 -c 500 "$R/bwa-mem2/index/$C/$RG/$RG.fasta.gz" /dev/stdin 2> bwa.log \
  | ax "$SAM" samtools sort -T tmp.s -o realigned.bam - 2> sort.log
ax "$SAM" samtools view realigned.bam | ax "$GFI" gfainject --gfa "$R/odgi/view/$C/$RG/$RG.gfa.gz" --sam - --alt-hits 10000 | gzip > gaf.gz 2> gfainject.log
ax "$GP" /opt/gafpack/target/release/gafpack --gfa "$R/odgi/view/$C/$RG/$RG.gfa.gz" --gaf gaf.gz --len-scale --weight-queries | gzip > cov.gz 2> gafpack.log
P=$R/odgi/paths/$C/$RG/$RG
ax "$CO" /opt/cosigt -p "$P.tsv.gz" -g cov.gz -c "$R/cluster/$C/$RG/$RG.clusters.json" -o "$D/cosigt" -i "$s" --ploidy 2 -m "$P.mask.tsv" > cosigt.log 2>&1
log "reads: $(zcat mapped.fa.gz | grep -c '^>') mapped, $(zcat unmapped.fa.gz | grep -c '^>') unmapped kept; GAF records $(zcat gaf.gz | wc -l)"
log "reproduced call: $(tail -n 1 cosigt/*.cosigt_genotype.tsv); pipeline call: $(tail -n 1 "$R/cosigt/$s/$C/$RG/$RG.cosigt_genotype.tsv")"
python3 -I "$S/cosigt_case.py" "$P.tsv.gz" cov.gz "$P.mask.tsv" "$R/odgi/view/$C/$RG/$RG.node.length.tsv" > case.txt
log "end COSIGT case $RG $s"
