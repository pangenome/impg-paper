#!/usr/bin/env bash
# Classify the homologs SYNG reports against two alignments of the same 7 S. cerevisiae haplotypes: the FastGA PAF with the impg
# default (haplotype seeds, 1:1, yeast12nd, impg e1aad21) and the wfmash PAF (yeast12, no filter). impg query -b REGIONS -d 100 on
# each input, then 18-classify.py: per region and haplotype, a SYNG interval overlapping an alignment interval is "same", one that
# overlaps none is "SYNG only" (paralog on another chromosome, or same chromosome), an alignment interval no SYNG interval overlaps is
# "PAF only"; SYNG-only intervals get their identity to the query region from minimap2 asm20.
# Usage: 18-classify.sh <build name> <regions BED (chrom start end name)> <label> [VAR=value ...]   (env for the SYNG query)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
U=$W/bin/$1.impg; R=$2; L=$3; shift 3; O=$W/classify/$L; mkdir -p $O
TOOLS=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin   # minimap2, samtools (introgression-ctl 07-ctl-config.sh)
FG=$B/align/yeast12nd/fastga/none/paf/aln/alignments.paf; WF=$B/align/yeast12/wfmash/none/paf/aln/alignments.paf
log "start: $U ($($U --version)), regions $R ($(wc -l < $R)), env: $*, $THREADS threads on cores $CORES"
cut -f1-4 $R > $O/regions.bed
env "$@" $U query -a $SYNG --syng-max-chain-gap $GAP --sequence-files $SFA -b $O/regions.bed -d 100 -o bedpe -t $THREADS > $O/syng.bedpe 2> $O/syng.log
for x in fastga=$FG wfmash=$WF; do
  n=${x%%=*}; p=${x#*=}
  [ -s $W/classify/$n.$(basename $R).bedpe ] || $U query -a $p -i $W/classify/$n.impg --subset-sequence-list $CER -b $O/regions.bed -d 100 -o bedpe \
    -t $THREADS > $W/classify/$n.$(basename $R).bedpe 2> $W/classify/$n.$(basename $R).log
done
PATH=$TOOLS:$PATH /usr/bin/python3 -I $W/scripts/18-classify.py $O/regions.bed $O/syng.bedpe $W/classify/fastga.$(basename $R).bedpe \
  $W/classify/wfmash.$(basename $R).bedpe $SFA $O $THREADS > $O/summary.tsv 2> $O/classify.log
cat $O/summary.tsv >&2
log end
