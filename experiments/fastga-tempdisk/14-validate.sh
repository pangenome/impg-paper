#!/usr/bin/env bash
# Checks of the method on yeast12 (7 S. cerevisiae, 2 S. paradoxus, 3 S. kudriavzevii), before the 48-haplotype runs:
# (1) the sweepga 81ee448 CLI with SW_FILTER and -H -f2 gives the same PAF as impg align's default (sorted md5);
# (2) B built from pieces (old seeds within S. cerevisiae; -H for non-cerevisiae->cerevisiae, cerevisiae->non-cerevisiae
#     with two FASTA files, and among non-cerevisiae) against the one-run default (compared by 16-stats.sh).
# Usage: 14-validate.sh   (on lambda01)
source "$(dirname "$0")/alt.sh"
S=$W/scripts; V=$W/val; Y=$ROOT/input/yeast12; mkdir -p "$V"
P() { "$S/12-piece.sh" "$@"; }
haps() { awk -F'\t' -v w="$2" '($2 == "Saccharomyces cerevisiae") == (w == "cer") {print $1}' "$1"; }
mkfa "$V/y12cer" "$Y.fa" $(haps "$Y.species.tsv" cer); mkfa "$V/y12non" "$Y.fa" $(haps "$Y.species.tsv" non)
P v-new impg "$Y.fa"
P v-new-sweepga sweepga "$Y.fa" "${HSEEDS[@]}"
P v-old11 impg "$Y.fa" --fastga-global-seeds --num-mappings 1:1
P v-b1 impg "$V/y12cer.fa" --fastga-global-seeds --num-mappings 1:1
P v-b2 sweepga "$V/y12cer.fa" "$V/y12non.fa" "${HSEEDS[@]}"
P v-b3 sweepga "$V/y12non.fa" "$V/y12cer.fa" "${HSEEDS[@]}"
P v-b4 impg "$V/y12non.fa"
a=$(sort "$W/pieces/v-new/out.paf" | md5sum | cut -c1-32); b=$(sort "$W/pieces/v-new-sweepga/out.paf" | md5sum | cut -c1-32)
log "check 1: impg default vs sweepga CLI on yeast12, sorted PAF md5 $a vs $b, records $(wc -l < "$W/pieces/v-new/out.paf") vs $(wc -l < "$W/pieces/v-new-sweepga/out.paf")"
[ "$a" = "$b" ]
