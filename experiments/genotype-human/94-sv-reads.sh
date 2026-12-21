#!/usr/bin/env bash
# Reads of the COSIGT SV benchmark (93-sv-prep.sh), one sample, lambda01, as the CMRG holdout (58-holdout-aws-cram.sh, 53-holdout-reads.sh):
# CRAM + CRAI from the 1000 Genomes AWS mirror, md5 against the 1000 Genomes sequence indexes, subset realignment (03-reads.sh with the SV
# regions +- 20 kb), then impg recruit (impg 32933b8, the holdout build) on COSIGT's SV alignment BEDs and region FASTAs.
# NA24385 is a GIAB HiSeqX BAM on ENA (ERR3684866, Isaac on GRCh38 + decoy, 136,809,435,483 bytes): curl from EBI, samtools quickcheck
# and index, read by 03-reads.sh under the .final.cram name (htslib reads BAM content by magic, index NAME.bai).
# Usage: 94-sv-reads.sh SAMPLE THREADS CPUS
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd); source "$S0/config.sh"
s=$1; T=$2; CPUS=$3; SV=/moosefs/guarracino/impg-paper/genotype-human-sv; RS=$S0/resources/svs; R=$SV/cosigt-run/results
H=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human/holdout; B=$H/impg-target/release/impg; A=https://1000genomes.s3.amazonaws.com
export READS_OUT=$SV/reads READS_CRAM=$SV/cram READS_BED=$RS/svs_refined.hgsvcv3.bed
mkdir -p "$READS_CRAM" "$READS_OUT" "$SV/recruit"; cd "$READS_CRAM"
log "start SV reads $s: $T threads, cores $CPUS"
u=$(grep "/$s.final.cram$\|_${s}_" "$RS/1000G.hgsvcv3.txt"); [ "$(echo "$u" | grep -c .)" -eq 1 ] || { log "$s: expected one URL, got '$u'"; exit 1; }
if [ ! -s "$s.final.cram.ok" ]; then
  if [[ $u == *.final.cram ]]; then
    k=$(echo "$u" | grep -o "ERR[0-9]*/$s.final.cram"); key=""
    for p in 1000G_2504_high_coverage/data 1000G_2504_high_coverage/additional_698_related/data; do curl -sfI "$A/$p/$k" > /dev/null && { key=$p/$k; break; }; done
    [ -n "$key" ] || { log "$s: $k not on $A"; exit 1; }
    md5=$(awk -F'\t' -v f="$s.final.cram" '$1 ~ "/"f"$" {print $2}' "$CRAM"/1000G_*.sequence.index | sort -u)
    [ "$(echo "$md5" | grep -c .)" -eq 1 ] || { log "$s: expected one md5 in the sequence indexes, got '$md5'"; exit 1; }
    for x in "" .crai; do timed "$SV/logs/download.tsv" "$s.final.cram$x.aws" curl -sS --retry 20 --retry-all-errors -o "$s.final.cram$x.part" "$A/$key$x"; mv "$s.final.cram$x.part" "$s.final.cram$x"; done
    got=$(md5sum < "$s.final.cram" | cut -d' ' -f1); [ "$got" = "$md5" ] || { log "$s: md5 $got differs from the index md5 $md5"; exit 1; }
    samtools quickcheck "$s.final.cram"; echo "$md5" > "$s.final.cram.ok"
  else
    timed "$SV/logs/download.tsv" "$s.bam.ebi" curl -sS --retry 50 --retry-all-errors -C - -o "$s.final.cram.part" "${u/ftp:\/\//http://}"
    [ "$(stat -c %s "$s.final.cram.part")" -eq 136809435483 ] || { log "$s: size $(stat -c %s "$s.final.cram.part")"; exit 1; }
    mv "$s.final.cram.part" "$s.final.cram"; samtools quickcheck "$s.final.cram"; taskset -c "$CPUS" samtools index -b -@ 8 "$s.final.cram" "$s.final.cram.bai"
    echo "size 136809435483, no md5 published" > "$s.final.cram.ok"
  fi
  log "$s: $(stat -c %s "$s.final.cram") bytes, $(cat "$s.final.cram.ok")"
fi
# the bwa index of REF is the CMRG one (03-reads.sh index wrote it next to REF)
[ -s "$READS/bwa_index.done" ]; [ -s "$READS_OUT/bwa_index.done" ] || cp "$READS/bwa_index.done" "$READS_OUT/bwa_index.done"
taskset -c "$CPUS" bash "$S0/03-reads.sh" "$s" "$T"
while [ ! -s "$SV/cosigt-run/done.graph" ]; do log "$s: waiting for COSIGT's SV graph phase"; sleep 300; done
[ "$(cat "$SV/cosigt-run/done.graph")" = 0 ]
if [ ! -s "$SV/recruit.bed" ]; then
  while read -r c st en g; do r=${c}_${st}_${en}; zcat "$R/bedtools/alignment_bed/$c/$r/$r.bed.gz" | awk -v r="$r" -v OFS='\t' '{print $1, $2, $3, r}'; done < "$RS/svs_refined.hgsvcv3.bed" > "$SV/recruit.bed.$s"
  while read -r c st en g; do r=${c}_${st}_${en}; printf '%s\t%s\n' "$r" "$R/bedtools/getfasta/$c/$r/$r.fasta.gz"; done < "$RS/svs_refined.hgsvcv3.bed" > "$SV/recruit.seqs.tsv.$s"
  mv "$SV/recruit.seqs.tsv.$s" "$SV/recruit.seqs.tsv"; mv "$SV/recruit.bed.$s" "$SV/recruit.bed"
  log "recruit BED: $(wc -l < "$SV/recruit.bed") rows for $(cut -f4 "$SV/recruit.bed" | sort -u | wc -l) regions"
fi
D=$SV/recruit/$s; mkdir -p "$D"
taskset -c "$CPUS" /usr/bin/time -f '%e\t%U\t%S\t%M' -o "$D.time" "$B" recruit -a "$READS_OUT/$s/realigned.bam" -r "$REF" -b "$SV/recruit.bed" -s "$SV/recruit.seqs.tsv" -O "$D" -t "$T" -v 1 > "$D.log" 2>&1
log "$s: impg recruit wall/user/sys/RSS $(tr '\t' ' ' < "$D.time"), $(ls "$D"/*.mapped.fa.gz | wc -l) mapped and $(ls "$D"/*.unmapped.fa.gz | wc -l) unmapped files"
[ "$(ls "$D"/*.mapped.fa.gz | wc -l)" -eq 265 ] && [ "$(ls "$D"/*.unmapped.fa.gz | wc -l)" -eq 265 ]
echo 0 > "$D.done"; log "end SV reads $s"
