#!/usr/bin/env bash
# Reads of the COSIGT SV benchmark (93-sv-prep.sh), one sample, lambda01, as the CMRG holdout (58-holdout-aws-cram.sh, 53-holdout-reads.sh):
# CRAM + CRAI from the 1000 Genomes AWS mirror, md5 against the 1000 Genomes sequence indexes, subset realignment (03-reads.sh with the SV
# regions +- 20 kb), then impg recruit (impg 32933b8, the holdout build) on COSIGT's SV alignment BEDs and region FASTAs.
# NA24385: the paper lists a GIAB HiSeqX BAM on ENA (ERR3684866, 136,809,435,483 bytes), which ENA served at 0.3 MB/s on 2026-12-21. We take
# the same run from the SRA copy on AWS (sra-pub-run-odp, 72,768,005,067 bytes), stream it with fasterq-dump --split-spot (sra-tools 3.4.1)
# into bwa mem -p (pairs by name), and realign every read (the paper's whole-file realignment, not the subset of 03-reads.sh).
# Usage: 94-sv-reads.sh SAMPLE THREADS CPUS
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd); source "$S0/config.sh"
s=$1; T=$2; CPUS=$3; SV=/moosefs/guarracino/impg-paper/genotype-human-sv; RS=$S0/resources/svs; R=$SV/cosigt-run/results
H=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human/holdout; B=$H/impg-target/release/impg; A=https://1000genomes.s3.amazonaws.com
export READS_OUT=$SV/reads READS_CRAM=$SV/cram READS_BED=$RS/svs_refined.hgsvcv3.bed
mkdir -p "$READS_CRAM" "$READS_OUT" "$SV/recruit"; cd "$READS_CRAM"
log "start SV reads $s: $T threads, cores $CPUS"
u=$(grep "/$s.final.cram$\|_${s}_" "$RS/1000G.hgsvcv3.txt"); [ "$(echo "$u" | grep -c .)" -eq 1 ] || { log "$s: expected one URL, got '$u'"; exit 1; }
[ -s "$READS/bwa_index.done" ]   # the bwa index of REF is the CMRG one (03-reads.sh index wrote it next to REF)
if [[ $u == *.final.cram ]]; then
  if [ ! -s "$s.final.cram.ok" ]; then
    k=$(echo "$u" | grep -o "ERR[0-9]*/$s.final.cram"); key=""
    for p in 1000G_2504_high_coverage/data 1000G_2504_high_coverage/additional_698_related/data; do curl -sfI "$A/$p/$k" > /dev/null && { key=$p/$k; break; }; done
    [ -n "$key" ] || { log "$s: $k not on $A"; exit 1; }
    md5=$(awk -F'\t' -v f="$s.final.cram" '$1 ~ "/"f"$" {print $2}' "$CRAM"/1000G_*.sequence.index | sort -u)
    [ "$(echo "$md5" | grep -c .)" -eq 1 ] || { log "$s: expected one md5 in the sequence indexes, got '$md5'"; exit 1; }
    for x in "" .crai; do timed "$SV/logs/download.tsv" "$s.final.cram$x.aws" curl -sS --retry 20 --retry-all-errors -o "$s.final.cram$x.part" "$A/$key$x"; mv "$s.final.cram$x.part" "$s.final.cram$x"; done
    got=$(md5sum < "$s.final.cram" | cut -d' ' -f1); [ "$got" = "$md5" ] || { log "$s: md5 $got differs from the index md5 $md5"; exit 1; }
    samtools quickcheck "$s.final.cram"; echo "$md5" > "$s.final.cram.ok"; log "$s: $(stat -c %s "$s.final.cram") bytes, md5 $md5 ok"
  fi
  [ -s "$READS_OUT/bwa_index.done" ] || cp "$READS/bwa_index.done" "$READS_OUT/bwa_index.done"
  taskset -c "$CPUS" bash "$S0/03-reads.sh" "$s" "$T"
else
  [ "$s" = NA24385 ]; X=ERR3684866; D=$READS_OUT/$s; mkdir -p "$D"
  if [ ! -s "$X.sra.ok" ]; then
    timed "$SV/logs/download.tsv" "$X.sra.aws" curl -sS --retry 20 --retry-all-errors -C - -o "$X.sra.part" "https://sra-pub-run-odp.s3.amazonaws.com/sra/$X/$X"
    [ "$(stat -c %s "$X.sra.part")" -eq 72768005067 ] || { log "$X: $(stat -c %s "$X.sra.part") bytes, expected 72768005067"; exit 1; }
    mv "$X.sra.part" "$X.sra"; apptainer exec -B "$SV" "$SV/containers/sra-tools-3.4.1.sif" vdb-validate "$X.sra" 2> "$X.validate.log"; echo ok > "$X.sra.ok"
  fi
  # the run is aligned (cSRA): fasterq-dump reads the reference sequences, which NCBI's resolver served with HTTP 500 errors on 2026-12-21,
  # so we fetch every reference of align-info next to the run file, where sra-tools looks first
  if [ ! -s "$X.refs.ok" ]; then
    apptainer exec -B "$SV" "$SV/containers/sra-tools-3.4.1.sif" align-info "$READS_CRAM/$X.sra" > "$X.refs.tsv"
    awk -F, '$4 ~ /^remote::/ {sub("remote::", "", $4); print $1 "\t" $4}' "$X.refs.tsv" > "$X.refs.remote.tsv"
    log "$X: $(wc -l < "$X.refs.tsv") references, $(wc -l < "$X.refs.remote.tsv") remote"
    awk -F'\t' '{print $1, $2}' "$X.refs.remote.tsv" | xargs -P 16 -L1 bash -c '[ -s "$0" ] || { curl -sSf --retry 20 --retry-all-errors -o "$0.part" "$1" && mv "$0.part" "$0"; }'
    n=$(cut -f1 "$X.refs.remote.tsv" | while read -r a; do [ -s "$a" ] && echo "$a"; done | wc -l); [ "$n" -eq "$(wc -l < "$X.refs.remote.tsv")" ] || { log "$X: $n references fetched"; exit 1; }
    echo ok > "$X.refs.ok"
  fi
  if [ ! -s "$D/realigned.bam.bai" ]; then
    BWA="apptainer exec -B $W $W/containers/2f5380967440a83c1bd58df97f9c8625.simg bwa"
    timed "$SV/logs/reads.steps.tsv" "$s.whole_bwa_mem" taskset -c "$CPUS" bash -c "set -euo pipefail; apptainer exec -B '$SV' '$SV/containers/sra-tools-3.4.1.sif' fasterq-dump --split-spot --stdout -e 8 -t '$D' '$READS_CRAM/$X.sra' 2> '$D/fasterq.log' \
      | $BWA mem -p -Y -K 100000000 -t $T '$REF' - 2> '$D/bwa.log' | samtools sort -@ 16 -m 4G -T '$D/sort.tmp' -o '$D/realigned.bam' -"
    samtools index -@ 16 "$D/realigned.bam"
  fi
  log "$s: realigned BAM flagstat: $(samtools flagstat -@ 8 "$D/realigned.bam" | head -n 7 | tr '\n' ';')"
fi
# impg recruit needs COSIGT's SV graph phase; without it we stop here and 93-sv-prep.sh recruit runs this script again later
[ -s "$SV/cosigt-run/done.graph" ] || { log "$s: reads done, recruit waits for COSIGT's SV graph phase"; exit 0; }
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
