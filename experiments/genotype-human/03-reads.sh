#!/usr/bin/env bash
# COSIGT input 2 (paper, Methods "Short-read realignment"): the 1000 Genomes CRAMs are aligned to GRCh38 with ALT, decoy,
# HLA and EBV contigs; COSIGT realigned every read with bwa mem -Y -K 100000000 to the GENCODE 46 GRCh38 primary assembly
# and then used (a) the reads overlapping each region (samtools view -L) and (b) the unmapped reads (samtools view -f 4).
# We realign only the read pairs that can end up in (a) or (b): a pair is kept when either primary record (no 0x100,
# 0x800) is unmapped, has an unmapped mate, lies or has its mate on a non-primary contig (ALT, decoy, HLA, EBV), or lies
# or has its mate within MARGIN bp of a CMRG region.
# Not reproduced: a pair placed on the primary assembly outside every region whose realignment moves it into a region
# (through an equal-score tie, which bwa mem breaks by the read's index in the input, or through pairing, whose insert-size
# estimate depends on the batch content); 03c-whole.sh realigns the whole CRAM of one sample to measure this.
# Steps: index (bwa index of REF, once), SAMPLE (subset, FASTQ, bwa mem 0.7.18, sorted BAM + index).
# Usage: 03-reads.sh index | 03-reads.sh SAMPLE THREADS
set -euxo pipefail
source "${CONF:-$(dirname "$0")/config.sh}"   # CONF: settings of a tux node (98-cross.sh)
BWA=${BWA:-apptainer exec -B $W $W/containers/2f5380967440a83c1bd58df97f9c8625.simg bwa}   # docker://davidebolo1993/bwa:0.7.18 (COSIGT 4b345e6 bwa container)
MARGIN=20000
O=${READS_OUT:-$READS}; mkdir -p "$O"   # READS_OUT, READS_CRAM, READS_BED: the SV benchmark (94-sv-reads.sh)
if [ "$1" = index ]; then
  [ -s "$O/bwa_index.done" ] || { timed "$O/steps.tsv" bwa_index $BWA index "$REF"; echo done > "$O/bwa_index.done"; }
  exit 0
fi
s=$1; T=$2; C=${READS_CRAM:-$CRAM}/$s.final.cram
[ -s "$C.ok" ] || { log "$s: CRAM not downloaded and checked"; exit 1; }
D=$O/$s; mkdir -p "$D"; cd "$D"
# non-primary contigs of the CRAM header: one contiguous block of reference ids from K on
samtools view -H "$C" | awk -F'\t' '$1 == "@SQ" {sub("SN:", "", $2); print n++ "\t" $2}' > sq.tsv
awk -F'\t' '$2 ~ /(_alt|_decoy)$|^HLA-|^chrEBV$/' sq.tsv > nonprimary.tsv
K=$(head -1 nonprimary.tsv | cut -f1); N=$(wc -l < sq.tsv)
[ "$(wc -l < nonprimary.tsv)" -eq $((N - K)) ] || { log "$s: non-primary contigs are not one block at the end of the header"; exit 1; }
[ "$(awk -F'\t' -v k="$K" '$1 < k && $2 ~ /^chr([0-9]+|X|Y|M)$|_random$|^chrUn_/' sq.tsv | wc -l)" -eq "$K" ] || { log "$s: unexpected contig below id $K"; exit 1; }
# A: full scan with a cheap filter (unmapped, mate unmapped, read or mate on a non-primary contig)
# B: index query of the regions +- MARGIN (reads lying there), C: the mates of B lying outside B (fetched by name at their
# positions). A filter with one clause per region over the whole CRAM ran at about 25,000 records/s, too slow for 1.7e9.
awk -F'\t' -v m="$MARGIN" -v OFS='\t' '{s = $2 - m; if (s < 0) s = 0; print $1, s, $3 + m}' "${READS_BED:-$RES/cmrgs_refined.hprcy1.bed}" | sort -k1,1 -k2,2n > margin.bed
log "$s: $N header contigs, non-primary from id $K ($(cut -f2 nonprimary.tsv | sed -E 's/.*(_alt|_decoy)$/\1/; s/^HLA-.*/HLA/; s/^chrEBV$/EBV/' | sort | uniq -c | awk '{printf "%s %s, ", $2, $1}')), $(wc -l < margin.bed) regions +- $MARGIN bp"
if [ ! -s subset.done ]; then
  timed "$O/steps.tsv" "$s.subset_A" samtools view -@ 8 -T "$DECOY" -b -F 0x900 -e "flag.unmap || flag.munmap || refid >= $K || mrefid >= $K" -o A.bam "$C"
  timed "$O/steps.tsv" "$s.subset_B" samtools view -@ 8 -T "$DECOY" -b -F 0x900 -L margin.bed -M -o B.bam "$C"
  # mates of B that lie on the primary assembly outside every margin region
  samtools view B.bam | awk -F'\t' -v OFS='\t' 'NR == FNR {k = ++n[$1]; a[$1, k] = $2; b[$1, k] = $3; next}
    $7 != "*" {mc = ($7 == "=") ? $3 : $7; if (mc ~ /(_alt|_decoy)$|^HLA-|^chrEBV$/) next; ins = 0
      for (i = 1; i <= n[mc]; i++) if ($8 > a[mc, i] && $8 <= b[mc, i]) {ins = 1; break}
      if (!ins) {print $1 > "C.names"; print mc, $8 - 1, $8}}' margin.bed - | sort -k1,1 -k2,2n -u > C.bed
  touch C.names
  timed "$O/steps.tsv" "$s.subset_C" samtools view -@ 8 -T "$DECOY" -b -F 0x900 -L C.bed -M -N C.names -o C.bam "$C"
  log "$s: A $(samtools view -c A.bam) records, B $(samtools view -c B.bam), C $(samtools view -c C.bam) (for $(sort -u C.names | wc -l) names)"
  # one record per (name, flag): A and B overlap (an unmapped mate placed in a region)
  timed "$O/steps.tsv" "$s.subset_fastq" bash -c "set -euo pipefail; samtools cat A.bam B.bam C.bam | samtools sort -n -@ 8 -m 2G -T nsort.tmp -O SAM - | awk -F'\t' '/^@/ {print; next} {k = \$1 \"\t\" \$2; if (k != p) print; else d++; p = k} END {print d + 0 > \"dedup.count\"}' | samtools fastq -@ 8 -n -1 R1.fq.gz -2 R2.fq.gz -0 other.fq.gz -s single.fq.gz - 2> fastq.log"
  log "$s: $(cat dedup.count) duplicate records left out"
  rm A.bam B.bam C.bam
  echo done > subset.done
fi
r1=$(zcat R1.fq.gz | awk 'END {print NR / 4}'); r2=$(zcat R2.fq.gz | awk 'END {print NR / 4}')
o=$(zcat other.fq.gz single.fq.gz | awk 'END {print NR / 4}')
log "$s: $r1 + $r2 paired reads kept for realignment, $o unpaired (left out: no mate among the kept records); $(cat fastq.log | tr '\n' ' ')"
[ "$r1" -eq "$r2" ] || { log "$s: R1 and R2 counts differ"; exit 1; }
if [ ! -s realigned.bam.bai ]; then
  while [ ! -s "$O/bwa_index.done" ]; do log "$s: waiting for the bwa index of $REF"; sleep 300; done
  timed "$O/steps.tsv" "$s.bwa_mem" bash -c "set -euo pipefail; $BWA mem -Y -K 100000000 -t $T '$REF' R1.fq.gz R2.fq.gz 2> bwa.log | samtools sort -@ 8 -m 2G -T sort.tmp -o realigned.bam -"
  samtools index realigned.bam
fi
log "$s: realigned BAM flagstat: $(samtools flagstat -@ 4 realigned.bam | head -n 7 | tr '\n' ';')"
log "end reads $s"
