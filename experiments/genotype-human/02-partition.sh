#!/usr/bin/env bash
# COSIGT input 1 (paper, Methods "Assembly selection"): the HPRCy1 haplotypes partitioned by chromosome with the published
# per-chromosome contig lists (resources/assemblies/hprcy1.bychrom/chrN.ids.txt, PanSN names, CHM13 included as
# chm13v2#1#chrN), one bgzipped FASTA + .fai per chromosome, and the COSIGT assemblies.tsv.
# A contig listed for two chromosomes, a listed contig missing from the assemblies, or a CHM13 chromosome missing stops the run.
# Usage: 02-partition.sh THREADS
set -euxo pipefail
source "$(dirname "$0")/config.sh"
T=$1
mkdir -p "$PART/tmp"; cd "$PART"
L=$RES/assemblies/hprcy1.bychrom
CHRS=$(ls "$L" | sed 's/.ids.txt//' | sort -V)
for c in $CHRS; do awk -v c="$c" '{print $1 "\t" c}' "$L/$c.ids.txt"; done > contig2chr.tsv
dup=$(cut -f1 contig2chr.tsv | sort | uniq -d | wc -l); [ "$dup" -eq 0 ] || { log "$dup contigs are listed for more than one chromosome"; exit 1; }
log "published lists: $(wc -l < contig2chr.tsv) contigs, $(echo $CHRS | wc -w) chromosomes, $(grep -c '^chm13v2#' contig2chr.tsv) CHM13 contigs"
# one pass per assembly: keep the listed contigs, write them to tmp/<chr>/<assembly>.fa
split_one() {
  local f=$1 b; b=$(basename "$f" .fa.gz)
  [ -s "tmp/$b.done" ] && return 0
  zcat "$f" | awk -v b="$b" -v map=contig2chr.tsv 'BEGIN {while ((getline l < map) > 0) {split(l, a, "\t"); c[a[1]] = a[2]}}
    /^>/ {n = substr($1, 2); out = (n in c) ? "tmp/" c[n] "/" b ".fa" : ""; if (out != "") {kept++; print n > "tmp/" b ".names"} else dropped++}
    out != "" {print > out}
    END {print kept + 0, dropped + 0 > "tmp/" b ".counts"}'
  echo done > "tmp/$b.done"
}
export -f split_one
for c in $CHRS; do mkdir -p "tmp/$c"; done
ls "$ASM"/*.fa.gz | xargs -P "$T" -I{} bash -c 'set -euo pipefail; split_one {}'
zcat "$CHM13" | awk 'BEGIN {while ((getline l < "contig2chr.tsv") > 0) {split(l, a, "\t"); c[a[1]] = a[2]}}
  /^>/ {n = "chm13v2#1#" substr($1, 2); out = (n in c) ? "tmp/" c[n] "/chm13.fa" : ""; if (out != "") {print ">" n > out; print n > "tmp/chm13.names"; next}}
  out != "" {print > out}'
for b in "$ASM"/*.fa.gz; do b=$(basename "$b" .fa.gz); log "$b: kept dropped contigs $(cat "tmp/$b.counts")"; done
cat tmp/*.names | sort > found.txt
miss=$(cut -f1 contig2chr.tsv | sort | comm -23 - found.txt | wc -l)
[ "$miss" -eq 0 ] || { log "$miss listed contigs not found in the assemblies: $(cut -f1 contig2chr.tsv | sort | comm -23 - found.txt | head -5 | paste -sd,)"; exit 1; }
printf 'chromosome\tfasta\n' > assemblies.tsv
for c in $CHRS; do
  [ -s "$c.fa.gz.fai" ] || { cat tmp/"$c"/*.fa | bgzip -@ "$T" > "$c.fa.gz.part"; mv "$c.fa.gz.part" "$c.fa.gz"; samtools faidx "$c.fa.gz"; }
  n=$(wc -l < "$c.fa.gz.fai"); e=$(wc -l < "$L/$c.ids.txt"); [ "$n" -eq "$e" ] || { log "$c: $n contigs written, $e listed"; exit 1; }
  printf '%s\t%s\n' "$c" "$PART/$c.fa.gz" >> assemblies.tsv
  log "$c: $n contigs from $(cut -d'#' -f1,2 "$c.fa.gz.fai" | sort -u | wc -l) haplotypes, $(awk '{s+=$2} END {print s}' "$c.fa.gz.fai") bp"
done
rm -rf tmp
log "end partition: $(wc -l < assemblies.tsv) lines in assemblies.tsv"
