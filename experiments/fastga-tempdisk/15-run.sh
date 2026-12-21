#!/usr/bin/env bash
# The pieces of each alternative on the 48 haplotypes, one after the other (12-piece.sh, CPUs $CPUS, $THREADS threads),
# and $W/alts.tsv (alternative, piece). old11: old seeds + 1:1 in one run (reference for the 1:1 records).
# B: old seeds within the 43 S. cerevisiae; -H -f2 for every pair with one of the 5 others (two-FASTA runs both ways, one
# run among the 5). C: groups from Mash (13-groups.py): old seeds within each group, -H -f2 from each group to the rest.
# A: per-haplotype-pair FastGA runs (--batch-bytes 1), old seeds. Usage: 15-run.sh   (on lambda01, detached)
source "$(dirname "$0")/alt.sh"
rm -f "$W/alt.done" "$W/alt.exit"; trap 'echo $? > "$W/alt.exit"; touch "$W/alt.done"' EXIT
S=$W/scripts; I=$W/input; OLD=(--fastga-global-seeds --num-mappings 1:1)
P() { "$S/12-piece.sh" "$@"; }
A=$W/alts.tsv; printf 'alternative\tpiece\n' > "$A"; alt() { printf '%s\t%s\n' "$1" "$2" >> "$A"; }
haps() { awk -F'\t' -v w="$2" '($2 == "Saccharomyces cerevisiae") == (w == "cer") {print $1}' "$1"; }
mkfa "$I/cer43" "$I/sub48.fa" $(haps "$I/sub48.species.tsv" cer); mkfa "$I/non5" "$I/sub48.fa" $(haps "$I/sub48.species.tsv" non)
P old11 impg "$I/sub48.fa" "${OLD[@]}"; alt old11 old11
P b1 impg "$I/cer43.fa" "${OLD[@]}"
P b2 sweepga "$I/cer43.fa" "$I/non5.fa" "${HSEEDS[@]}"
P b3 sweepga "$I/non5.fa" "$I/cer43.fa" "${HSEEDS[@]}"
P b4 impg "$I/non5.fa"
for p in b1 b2 b3 b4; do alt B $p; done
cer=$(sort "$I/cer43.haplotypes.txt" | md5sum)
while IFS=$'\t' read -r g n _ hl; do
  tr ',' '\n' <<< "$hl" > "$I/c-$g.list"; grep -vxF -f "$I/c-$g.list" "$I/sub48.haplotypes.txt" > "$I/c-$g.comp.list"
  if [ "$(sort "$I/c-$g.list" | md5sum)" = "$cer" ]; then
    log "C group $g = the 43 S. cerevisiae of B: within = piece b1, to the rest = piece b3"; alt C b1; alt C b3; continue
  fi
  mkfa "$I/c-$g" "$I/sub48.fa" $(cat "$I/c-$g.list"); mkfa "$I/c-$g-comp" "$I/sub48.fa" $(cat "$I/c-$g.comp.list")
  if [ "$n" -gt 1 ]; then P "c-$g-within" impg "$I/c-$g.fa" "${OLD[@]}" < /dev/null; alt C "c-$g-within"; fi
  P "c-$g-cross" sweepga "$I/c-$g-comp.fa" "$I/c-$g.fa" "${HSEEDS[@]}" < /dev/null; alt C "c-$g-cross"
done < <(tail -n +2 "$W/mash/sub48.groups.tsv")
# sweepga 81ee448 batch mode runs FastGA and ALNtoPAF from $FASTGA_BIN_DIR or PATH (fastga_integration.rs align_direct_paf),
# not from impg's build, and FastGA then calls GIXmake through sh (PATH): without both, impg 9d150ec --batch-bytes stops with
# "Failed to run FastGA: No such file or directory", then "sh: 1: GIXmake: not found". Both point to impg's own FastGA build.
PATH=$IMPG_DIR/target/release:$PATH FASTGA_BIN_DIR=$IMPG_DIR/target/release P A impg "$I/sub48.fa" "${OLD[@]}" --batch-bytes 1; alt A A
column -t -s$'\t' "$W/pieces.tsv" >&2
