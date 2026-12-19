#!/usr/bin/env bash
# Holdout of the FastGA filter (user 2026-12-18): reads of one sample, lambda01 (shared step, read by every method).
# Holdout samples, fixed before any run: positions 6-15 of resources/1000G.hprcy1.txt (HG00741 HG01071 HG01106 HG01109 HG01175
# HG01243 HG01258 HG01358 HG01361 HG01891), never used in the pilot or in the choice of --min-map-length 1k.
# Steps: CRAM download and md5 check (01-download.sh), subset realignment as in the pilot (03-reads.sh), then COSIGT's read
# recruitment with impg recruit (#448: mapped reads equal COSIGT's in content and order, unmapped reads equal as sets, 1,630 of
# 1,630 pilot sample-regions), on the region BEDs of COSIGT's make_alignment_bed rule and the region FASTAs of the pilot run.
# Usage: 53-holdout-reads.sh SAMPLE THREADS CPUS   (recruit only, for the check on a pilot sample: 53-holdout-reads.sh SAMPLE THREADS CPUS recruit)
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd); source "$S0/config.sh"
s=$1; T=$2; CPUS=$3; ONLY=${4:-}; H=$W/holdout; R=$W/cosigt-run/results; B=$H/impg-target/release/impg
log "start holdout reads $s: $T threads, cores $CPUS"
if [ -z "$ONLY" ]; then
  taskset -c "$CPUS" bash "$S0/01-download.sh" cram "$s"
  taskset -c "$CPUS" bash "$S0/03-reads.sh" "$s" "$T"
fi
while [ ! -s "$H/logs/build.done" ]; do log "$s: waiting for the impg build ($H/logs/build.done)"; sleep 120; done
# recruit inputs: region BED (COSIGT alignment BED, region name in column 4) and region FASTA list, written once
if [ ! -s "$H/recruit.bed" ]; then
  while read -r c st en g; do r=${c}_${st}_${en}; zcat "$R/bedtools/alignment_bed/$c/$r/$r.bed.gz" | awk -v r="$r" -v OFS='\t' '{print $1, $2, $3, r}'; done < "$RES/cmrgs_refined.hprcy1.bed" > "$H/recruit.bed.part"
  while read -r c st en g; do r=${c}_${st}_${en}; printf '%s\t%s\n' "$r" "$R/bedtools/getfasta/$c/$r/$r.fasta.gz"; done < "$RES/cmrgs_refined.hprcy1.bed" > "$H/recruit.seqs.tsv"
  mv "$H/recruit.bed.part" "$H/recruit.bed"
  log "recruit BED: $(wc -l < "$H/recruit.bed") rows for $(cut -f4 "$H/recruit.bed" | sort -u | wc -l) regions; FASTA list $(wc -l < "$H/recruit.seqs.tsv") rows"
fi
D=$H/recruit/$s; mkdir -p "$D"
taskset -c "$CPUS" /usr/bin/time -f '%e\t%U\t%S\t%M' -o "$D.time" "$B" recruit -a "$W/reads/$s/realigned.bam" -r "$REF" -b "$H/recruit.bed" -s "$H/recruit.seqs.tsv" -O "$D" -t "$T" -v 1 > "$D.log" 2>&1
printf '%s\trecruit\t%s\n' "$s" "$(cat "$D.time")" >> "$H/reads.steps.tsv"
log "$s: impg recruit wall/user/sys/RSS $(tr '\t' ' ' < "$D.time"), $(ls "$D"/*.mapped.fa.gz | wc -l) mapped and $(ls "$D"/*.unmapped.fa.gz | wc -l) unmapped files"
echo 0 > "$D.done"
log "end holdout reads $s"
