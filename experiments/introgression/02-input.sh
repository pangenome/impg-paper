#!/bin/bash
# Copy yeast11 FASTA, index and the FastGA and wfmash all-pairs PAFs from lambda01 (read only there), check sizes and record counts.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
log "start input copy from $LAMBDA"
mkdir -p $W/input
scp -q $LAMBDA/input/yeast11.fa $LAMBDA/input/yeast11.fa.fai $W/input/
scp -q $LAMBDA/align/yeast11/fastga/none/paf/aln/alignments.paf $W/input/yeast11.fastga.paf
scp -q $LAMBDA/align/yeast11/wfmash/none/paf/aln/alignments.paf $W/input/yeast11.wfmash.paf
ls -la $W/input
log "contigs: $(wc -l < $W/input/yeast11.fa.fai), bp: $(awk '{s+=$2} END{print s}' $W/input/yeast11.fa.fai)"
log "haplotypes: $(cut -f1 $W/input/yeast11.fa.fai | cut -d'#' -f1,2 | sort -u | tr '\n' ' ')"
for a in fastga wfmash; do log "$a PAF records: $(wc -l < $W/input/yeast11.$a.paf)"; done
log "end input copy"
