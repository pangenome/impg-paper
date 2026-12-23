#!/usr/bin/env bash
# Locityper on COSIGT's region sequences (paper, Methods "Locityper comparison": locityper add, preproc, genotype on the COSIGT haplotypes of each region).
# Steps: ref (k-mer counts), db (one database with all regions), reads SAMPLE, genotype SAMPLE.
# Reads: 03-reads.sh on the regions plus what Locityper fetches from an indexed BAM: its background region and every contig under 10 Mb.
# Usage: LV=1.2.0--ha6fb395_0 OUT=DIR BED=REGIONS RESULTS=COSIGT_RESULTS 100-locityper.sh ref|db|reads SAMPLE|genotype SAMPLE THREADS
set -euxo pipefail
source "${CONF:-$(dirname "$0")/config.sh}"
L=$ROOT/ci-tmp/locityper; mkdir -p "$OUT"; cd "$OUT"
LOC="apptainer exec -B $ROOT,/moosefs $L/containers/locityper-$LV.sif"
JF=$L/GRCh38.primary.k25.jf; step=$1
case $step in
  ref) timed "$L/steps.tsv" jellyfish $LOC jellyfish count --canonical --lower-count 2 --out-counter-len 2 --mer-len 25 --threads "$2" --size 3G --output "$JF" "$REF";;
  db)
    awk -F'\t' -v OFS='\t' -v r="$RESULTS/bedtools/getfasta" '{k = $1 "_" $2 "_" $3; print $1, $2, $3, k, r "/" $1 "/" k "/" k ".fasta.gz"}' "$BED" > loci.bed
    log "$(wc -l < loci.bed) regions"
    timed steps.tsv "target.$LV" $LOC locityper target -d "db.$LV" -r "$REF" -j "$JF" -L loci.bed -@ "$2" > "target.$LV.log" 2>&1
    log "$(ls -d db.$LV/loci/*/ | wc -l) regions in the database";;
  reads)
    h=$(dirname "$(readlink -f "$0")")
    { cut -f1-3 "$BED"; echo -e 'chr17\t72062000\t76562000'; awk -v OFS='\t' '$2 < 1e7 {print $1, 0, $2}' "$REF.fai"; } > reads.bed.$$; mv reads.bed.$$ reads.bed   # several persons at a time
    READS_OUT=$OUT/reads READS_BED=$OUT/reads.bed bash "$h/03-reads.sh" "$2" "$3";;
  genotype)
    s=$2; T=$3; mkdir -p "pre.$LV" "gt.$LV"
    timed steps.tsv "$s.preproc.$LV" $LOC locityper preproc -a "reads/$s/realigned.bam" -r "$REF" -j "$JF" -o "pre.$LV/$s" -@ "$T" > "pre.$LV/$s.log" 2>&1
    timed steps.tsv "$s.genotype.$LV" $LOC locityper genotype -a "reads/$s/realigned.bam" -r "$REF" -p "pre.$LV/$s" -d "db.$LV" -o "gt.$LV/$s" -s 1 -@ "$T" > "gt.$LV/$s.log" 2>&1
    log "$s: $(ls gt.$LV/$s/loci/*/res.json.gz | wc -l) regions called";;
esac
