#!/usr/bin/env bash
# Y3 on sub48 (48 haplotypes, experiments/fastga-tempdisk/00-subset.sh): wfmash alignments with one sparsify strategy (as yeast235/02-align.sh, PAF), impg index, and the
# 100 kb S288C#0 tiles projected at transitive depth 1, 2, 3 (as yeast235/05-region.sh: query -b tiles.bed -d 0 -x -m M -o bed).
# Usage: [SUB=sub43] y3-align.sh SPARSIFY THREADS   (on an octopus node; SPARSIFY none | giant:0.99 | tree:5:2:0.05). Writes $W/SPARSIFY/ and its done file.
set -euxo pipefail
export TZ=CET-1   # the laptop's zone (CET, UTC+1); octopus lacks the tzdata zone files
SP=$1; T=$2; S=${SP//:/_}
SUB=${SUB:-sub48}   # sub48, or sub43 (its 43 S. cerevisiae haplotypes)
W=/moosefs/guarracino/tmp/impg-paper/$SUB-y3; I=/moosefs/guarracino/tools/impg-main-9d150ec; FA=$W/input/$SUB.fa
O=$W/$S; TMP=/scratch/guarracino/tmp/impg-paper/$SUB-y3/$S
H=/moosefs/guarracino/tools/impg-main-69a9964   # wfmash and FastGA helpers: 69a9964 and 9d150ec differ only in gfasort (Cargo.lock)
export PATH=$I:$H:$PATH WFMASH_BIN=$H/wfmash   # wfmash-rs does not search PATH
export LD_LIBRARY_PATH=/moosefs/guarracino/tmp/impg-paper/paper-placeholders/deps-lib   # libhts, libjemalloc (octopus01 deps prefix) and libgsl.so.23 and libgslcblas.so.0 (octopus01 /usr/lib) for the octopus01-built wfmash
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
rm -f "$O.done"; mkdir -p "$O" "$TMP"
log "start y3-align: sparsify $SP, threads $T, host $(hostname), impg $($I/impg --version) ($(cat $I/BUILD.txt)), wfmash $WFMASH_BIN ($($WFMASH_BIN --version 2>&1 | head -1))"
[ "$(sha256sum < "$FA" | cut -d' ' -f1)" = "$(cut -d' ' -f1 "$FA.sha256")" ] || { log "sha256 of $FA differs from $FA.sha256"; exit 1; }
awk -F'\t' 'index($1, "S288C#0#") == 1 && $1 !~ /#chrMT$/ { for (s = 0; s < $2; s += 100000) print $1 "\t" s "\t" (s + 100000 < $2 ? s + 100000 : $2) }' "$FA.fai" > "$O/tiles.bed"
log "$(wc -l < "$O/tiles.bed") tiles, $(awk '{s += $3 - $2} END {print s}' "$O/tiles.bed") bp"
tm() { local n=$1 t0=$SECONDS; shift; "$@"; printf '%s\t%s\n' "$n" $((SECONDS - t0)) >> "$O/time.tsv"; }   # wall s; octopus has no GNU time
if [ ! -s "$O/aln/alignments.paf" ]; then
  tm align impg align --sequence-files "$FA" --format paf --aligner wfmash --sparsify "$SP" -o "$O/aln" --temp-dir "$TMP" -t "$T" -v 2 > "$O/align.log" 2>&1
fi
log "alignments: $(wc -l < "$O/aln/alignments.paf") records, $(stat -c %s "$O/aln/alignments.paf") bytes, $(cut -f1,6 "$O/aln/alignments.paf" | awk -F'\t' '{split($1, a, "#"); split($2, b, "#"); print a[1] "#" a[2] "\t" b[1] "#" b[2]}' | sort -u | wc -l) haplotype pairs (ordered)"
tm index impg index -a "$O/aln/alignments.paf" -i "$O/aln.impg" --sequence-files "$FA" -f -t "$T" > "$O/index.log" 2>&1
for m in 1 2 3; do
  tm query.m$m impg query -a "$O/aln/alignments.paf" -i "$O/aln.impg" -b "$O/tiles.bed" -d 0 -x -m $m -o bed -t "$T" > "$O/tiles.x.m$m.bed" 2> "$O/tiles.x.m$m.log"
  log "tiles -x -m $m: $(wc -l < "$O/tiles.x.m$m.bed") rows, $(awk '{s += $3 - $2} END {print s + 0}' "$O/tiles.x.m$m.bed") bp"
done
cat "$O/time.tsv" >&2
rm -rf "$TMP"
log "end y3-align"
echo 0 > "$O.done"
