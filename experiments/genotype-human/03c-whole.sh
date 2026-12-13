#!/usr/bin/env bash
# The paper's read realignment on the whole CRAM of one sample, to measure what the subset realignment of 03-reads.sh
# leaves out: every primary record pair (no 0x900) of the CRAM, grouped by name with samtools collate, as FASTQ to bwa
# 0.7.18 mem -Y -K 100000000 against the GENCODE 46 primary assembly (paper Methods), sorted BAM + index in
# reads/SAMPLE.whole/. Reads without a mate among the primary records are counted and left out, as in 03-reads.sh.
# Usage: 03c-whole.sh SAMPLE THREADS
set -euxo pipefail
source "$(dirname "$0")/config.sh"
BWA="apptainer exec -B $W $W/containers/2f5380967440a83c1bd58df97f9c8625.simg bwa"
s=$1; T=$2; C=$CRAM/$s.final.cram; O=$W/reads; D=$O/$s.whole
# /mnt/nvme3n1 had 66-111 GB free on 2026-12-12 15:30-15:45 MST (other users), so the sort temporary files and the BAM go
# to tmpfs (/dev/shm, 358 GB free), linked from D; the BAM is deleted after its COSIGT reads are extracted
M=/dev/shm/guarracino-genotype-human/$s.whole; mkdir -p "$M"
[ -s "$C.ok" ] || { log "$s: CRAM not downloaded and checked"; exit 1; }
[ -s "$O/bwa_index.done" ] || { log "no bwa index of $REF"; exit 1; }
mkdir -p "$D"; cd "$D"
log "start whole-CRAM realignment of $s: $C, $T threads, reference $REF"
if [ ! -s fastq.done ]; then
  timed "$O/steps.tsv" "$s.whole_fastq" bash -c "set -euo pipefail; samtools view -@ 8 -T '$DECOY' -u -F 0x900 '$C' | samtools collate -@ 8 -u -O -T collate.tmp - | samtools fastq -@ 8 -n -1 R1.fq.gz -2 R2.fq.gz -0 other.fq.gz -s single.fq.gz - 2> fastq.log"
  echo done > fastq.done
fi
# read counts cached in counts.txt (counting 58 GB of FASTQ takes about 25 min)
[ -s counts.txt ] || echo "$(zcat R1.fq.gz | awk 'END {print NR / 4}') $(zcat R2.fq.gz | awk 'END {print NR / 4}') $(zcat other.fq.gz single.fq.gz | awk 'END {print NR / 4}')" > counts.txt
read -r r1 r2 o < counts.txt
log "$s whole: $r1 + $r2 paired reads, $o unpaired left out; $(tr '\n' ' ' < fastq.log)"
[ "$r1" -eq "$r2" ] || { log "$s: R1 and R2 counts differ"; exit 1; }
if [ ! -s realigned.bam.bai ]; then
  timed "$O/steps.tsv" "$s.whole_bwa_mem" bash -c "set -euo pipefail; $BWA mem -Y -K 100000000 -t $T '$REF' R1.fq.gz R2.fq.gz 2> bwa.log | samtools sort -@ 16 -m 4G -T '$M/sort.tmp' -o '$M/realigned.bam' -"
  samtools index -@ 16 "$M/realigned.bam"
  ln -sfn "$M/realigned.bam" realigned.bam; ln -sfn "$M/realigned.bam.bai" realigned.bam.bai
fi
log "$s whole: realigned BAM flagstat: $(samtools flagstat -@ 16 realigned.bam | tr '\n' ';')"
rm -f R1.fq.gz R2.fq.gz other.fq.gz single.fq.gz
log "end whole-CRAM realignment of $s"
