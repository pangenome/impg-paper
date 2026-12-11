#!/usr/bin/env bash
# COSIGT inputs from the yeast12 genotyping data (same panel, same reads as experiments/yeast235/08-genotype.sh).
# - reference: S288C#0 with plain chromosome names (chrI ...); COSIGT renames it to pansn_prefix S288C#0#<chr> and adds
#   the reference interval of each region to its alleles, so S288C#0 is not repeated in the assemblies;
# - assemblies: one bgzipped FASTA per S288C chromosome with the contigs of the other 6 panel haplotypes whose name, without
#   the _N fragment suffix, is that chromosome (the translocated contig chrVIII_chrXII goes to both chrVIII and chrXII);
# - alignments: reads aligned to the reference with bwa-mem2 (COSIGT needs BAM/CRAM on its reference). Simulated BBF reads
#   (sim.D.fq = wgsim h1 R1, h1 R2, h2 R1, h2 R2 concatenated) are split by the /1, /2 name suffix into R1 and R2.
# Positive-control reads (01-positive-control.sh, posctl/pos.*.fq) are aligned the same way.
# Usage: 03-cosigt-inputs.sh   (lambda01, cores 0-31)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-check
I=$W/cosigt-inputs
Y=$ROOT/analysis/yeast12/genotype
PFA=$ROOT/input/yeast12-cer.fa
T=$I/steps.tsv
mkdir -p "$I/assemblies" "$I/bam"
export PATH=$TOOLS:$PATH
log "start COSIGT inputs from $PFA, reads in $Y and $ROOT/reads"
grep '^S288C#0#' "$PFA.fai" | cut -f1 | samtools faidx "$PFA" -r /dev/stdin | sed 's/^>S288C#0#/>/' > "$I/ref.fa"; samtools faidx "$I/ref.fa"
log "reference: $(cut -f1 "$I/ref.fa.fai" | paste -sd,), $(awk '{s += $2} END {print s}' "$I/ref.fa.fai") bp"
printf 'chromosome\tfasta\n' > "$I/assemblies.tsv"
for c in $(cut -f1 "$I/ref.fa.fai"); do
  grep -v '^S288C#0#' "$PFA.fai" | cut -f1 | awk -F'#' -v c="$c" '{n = $3; sub(/_[0-9]+$/, "", n); split(n, p, "_chr"); if (n == c || p[1] == c || "chr" p[2] == c) print}' > "$I/assemblies/$c.ids"
  if [ ! -s "$I/assemblies/$c.ids" ]; then log "$c: no contig in the other haplotypes, not in assemblies.tsv"; continue; fi
  samtools faidx "$PFA" -r "$I/assemblies/$c.ids" | bgzip -c > "$I/assemblies/$c.fa.gz"; samtools faidx "$I/assemblies/$c.fa.gz"
  printf '%s\t%s\n' "$c" "$I/assemblies/$c.fa.gz" >> "$I/assemblies.tsv"
  log "$c: $(wc -l < "$I/assemblies/$c.ids") contigs of $(cut -d'#' -f1,2 "$I/assemblies/$c.ids" | sort -u | paste -sd,)"
done
[ -s "$I/ref.fa.bwt.2bit.64" ] || timed "$T" bwa-mem2.index bwa-mem2 index "$I/ref.fa" > "$I/bwa-mem2.index.log" 2>&1
printf 'sample\talignment\n' > "$I/samples.tsv"
for s in sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30; do
  if [ -s "$I/bam/$s.bam.bai" ]; then log "$s: $I/bam/$s.bam exists, kept"; printf '%s\t%s\n' "$s" "$I/bam/$s.bam" >> "$I/samples.tsv"; continue; fi
  fq=$Y/$s.fq; [ "${s%%.*}" = pos ] && fq=$W/posctl/$s.fq
  if [ "$s" = sra.AIS ]; then r1=$ROOT/reads/ERR8603840_1.fastq.gz; r2=$ROOT/reads/ERR8603840_2.fastq.gz
  else
    r1=$I/bam/$s.R1.fq; r2=$I/bam/$s.R2.fq
    awk -v a="$r1" -v b="$r2" 'NR % 4 == 1 {o = ($1 ~ /\/1$/) ? a : ($1 ~ /\/2$/) ? b : ""; if (o == "") {print "read name without /1 or /2: " $1 > "/dev/stderr"; exit 1}} {print > o}' "$fq"
    [ "$(awk 'END {print NR}' "$r1")" = "$(awk 'END {print NR}' "$r2")" ] || { log "$s: R1 and R2 differ in length"; exit 1; }
  fi
  timed "$T" "$s.bwa-mem2" bash -c "bwa-mem2 mem -t $THREADS -R '@RG\tID:$s\tSM:$s' $I/ref.fa $r1 $r2 2> $I/bam/$s.bwa-mem2.log | samtools sort -@ 8 -o $I/bam/$s.bam - && samtools index $I/bam/$s.bam"
  log "$s: $(samtools view -c -F 0x900 "$I/bam/$s.bam") primary records, $(samtools view -c -f 4 "$I/bam/$s.bam") unmapped"
  [ "$s" = sra.AIS ] || rm "$r1" "$r2"
  printf '%s\t%s\n' "$s" "$I/bam/$s.bam" >> "$I/samples.tsv"
done
log "end COSIGT inputs"
