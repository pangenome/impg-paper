#!/usr/bin/env bash
# Full run, one sample: CRAM download (01-download.sh cram), subset realignment (03-reads.sh), then the COSIGT paper's
# downsampling of the realigned BAM to 1X, 2X and 5X (Methods: samtools view -s 42.0333, 42.0667, 42.1667; -s keeps a read
# by a hash of its name and the seed 42, so our subset BAM keeps the same reads as the whole BAM would).
# Writes READS/SAMPLE/realigned.{1X,2X,5X}.bam(.bai) and READS/SAMPLE/sample.done.
# Usage: FULL=1 15-sample.sh SAMPLE THREADS
set -euxo pipefail
source "$(dirname "$0")/config.sh"
s=$1; T=$2; D=$READS/$s
log "start sample $s: CRAM $CRAM, reads $D, $T threads"
[ -s "$D/realigned.bam.bai" ] || { bash "$S/01-download.sh" cram "$s"; bash "$S/03-reads.sh" "$s" "$T"; }
cd "$D"
n30=$(samtools view -c -@ 4 -F 0x900 realigned.bam)
for d in 1X 2X 5X; do
  if [ ! -s "realigned.$d.bam.bai" ]; then
    timed "$READS/steps.tsv" "$s.downsample.$d" samtools view -@ 4 -b -s "$(frac_of $d)" -o "realigned.$d.bam.part" realigned.bam
    mv "realigned.$d.bam.part" "realigned.$d.bam"; samtools index "realigned.$d.bam"
  fi
  n=$(samtools view -c -@ 4 -F 0x900 "realigned.$d.bam")
  log "$s $d: $n of $n30 primary records kept ($(awk -v a="$n" -v b="$n30" 'BEGIN {printf "%.4f", a / b}'), -s $(frac_of $d))"
done
echo 0 > sample.done
log "end sample $s"
