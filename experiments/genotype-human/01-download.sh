#!/usr/bin/env bash
# Downloads the public inputs of the COSIGT human benchmark (resources/ = cosigt_paper 3d84bf8 manifests):
#   ref   GENCODE 46 GRCh38 primary assembly (COSIGT reference, realignment target), the 1000 Genomes GRCh38 decoy reference
#         (decodes the CRAMs), CHM13 v2.0 maskedY rCRS (graph backbone added per chromosome)
#   asm   the 76 HPRC r2 v1.0.1 freeze_2 haplotype assemblies of the 38 HPRCy1 samples (resources/assemblies/hprcy1.txt)
#   cram  the 1000 Genomes high-coverage CRAMs + CRAI of SAMPLES (default: the pilot), checked against the md5 of the
#         1000 Genomes sequence index
# Every file goes to a .part name and is renamed only after its check (gzip -t, md5, or samtools quickcheck).
# Usage: 01-download.sh WHAT [SAMPLES...]   WHAT = ref | asm | cram
set -euxo pipefail
source "$(dirname "$0")/config.sh"
WHAT=$1; shift
get() {   # get URL OUT: aria2c with 4 connections, 30 tries 60 s apart, resumable
  [ -s "$2" ] && { log "have $2 ($(stat -c %s "$2") bytes)"; return 0; }
  timed "$DL/download.tsv" "$(basename "$2")" aria2c -q -x 4 -s 4 --max-tries=30 --retry-wait=60 -c --file-allocation=none -d "$(dirname "$2")" -o "$(basename "$2").part" "$1"
  mv "$2.part" "$2"; log "got $2 ($(stat -c %s "$2") bytes) from $1"
}
case $WHAT in
ref)
  mkdir -p "$DL/ref"; cd "$DL/ref"
  get "$(cat "$RES/grch38.primary.txt")" GRCh38.primary_assembly.genome.fa.gz
  [ -s "$REF.fai" ] || { gzip -t GRCh38.primary_assembly.genome.fa.gz; zcat GRCh38.primary_assembly.genome.fa.gz > "$REF.part"; mv "$REF.part" "$REF"; samtools faidx "$REF"; }
  get "$(cat "$RES/grch38.decoy.txt")" "$(basename "$DECOY")"
  [ -s "$DECOY.fai" ] || samtools faidx "$DECOY"
  get "$(cat "$RES/assemblies/chm13.txt")" "$(basename "$CHM13")"
  gzip -t "$CHM13"
  log "ref: $(wc -l < "$REF.fai") primary sequences ($(awk '{s+=$2} END {print s}' "$REF.fai") bp), $(wc -l < "$DECOY.fai") decoy-reference sequences"
  ;;
asm)
  mkdir -p "$ASM"; cd "$ASM"
  while read -r u; do
    f=$(basename "$u"); get "$u" "$f"
    [ -s "$f.ok" ] || { gzip -t "$f"; echo ok > "$f.ok"; }
  done < "$RES/assemblies/hprcy1.txt"
  log "asm: $(ls *.fa.gz | wc -l) of $(wc -l < "$RES/assemblies/hprcy1.txt") assemblies, $(du -shL . | cut -f1)"
  ;;
cram)
  mkdir -p "$CRAM"; cd "$CRAM"
  for idx in 1000G_2504_high_coverage.sequence.index 1000G_698_related_high_coverage.sequence.index; do
    get "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/$idx" "$idx"
  done
  for s in ${@:-$PILOT}; do
    [ -s "$s.final.cram.ok" ] && { log "$s: have CRAM"; continue; }
    u=$(grep "/$s.final.cram$" "$RES/1000G.hprcy1.txt"); [ -n "$u" ] || { log "$s not in 1000G.hprcy1.txt"; exit 1; }
    h=${u/ftp:\/\//http:\/\/}
    md5=$(awk -F'\t' -v f="$(basename "$u")" '$1 ~ "/"f"$" {print $2}' 1000G_*.sequence.index | sort -u)
    [ "$(echo "$md5" | grep -c .)" -eq 1 ] || { log "$s: expected one md5 in the sequence indexes, got '$md5'"; exit 1; }
    get "$h" "$s.final.cram"; get "$h.crai" "$s.final.cram.crai"
    got=$(md5sum "$s.final.cram" | cut -d' ' -f1)
    [ "$got" = "$md5" ] || { log "$s: md5 $got differs from the index md5 $md5"; exit 1; }
    samtools quickcheck "$s.final.cram"; echo "$md5" > "$s.final.cram.ok"
    log "$s: CRAM $(stat -c %s "$s.final.cram") bytes, md5 $md5 matches the 1000 Genomes index"
  done
  ;;
*) log "unknown WHAT $WHAT"; exit 1;;
esac
