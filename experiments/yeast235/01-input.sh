#!/usr/bin/env bash
# Step 1: record the input FASTA (checksum, size, haplotypes) and make the small test subset.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
mkdir -p "$ROOT/input"
ln -sf "$YEAST_FA" "$ROOT/input/yeast.fa"
ln -sf "$YEAST_FA.fai" "$ROOT/input/yeast.fa.fai"
sha256sum "$YEAST_FA" | tee "$ROOT/input/yeast.fa.sha256"
awk '{n++; bp+=$2} END{print "contigs", n, "bp", bp}' "$YEAST_FA.fai" | tee "$ROOT/input/yeast.stats.txt"
cut -f1 "$YEAST_FA.fai" | awk -F'#' '{print $1"#"$2}' | sort -u > "$ROOT/input/haplotypes.txt"
log "haplotypes: $(wc -l < "$ROOT/input/haplotypes.txt")"
# Test subsets: S288C#0 plus the first N-1 other haplotypes by name (SGDref#0 is a second copy of the S288C reference).
# yeast3 checks that every step runs; yeast9 is the smallest set where giant:0.99 (tree:2:1:0.01) and
# tree:5:2:0.05 can select fewer haplotype pairs than all pairs (5 nearest + 2 farthest < 8 others).
subset() {
  local n=$1 name=yeast$1
  { echo 'S288C#0'; grep -v -E '^(S288C|SGDref)#' "$ROOT/input/haplotypes.txt" | head -$((n - 1)); } > "$ROOT/input/$name.haplotypes.txt"
  cut -f1 "$YEAST_FA.fai" | grep -F -f <(sed 's/$/#/' "$ROOT/input/$name.haplotypes.txt") > "$ROOT/input/$name.contigs.txt"
  samtools faidx "$YEAST_FA" -r "$ROOT/input/$name.contigs.txt" > "$ROOT/input/$name.fa"
  samtools faidx "$ROOT/input/$name.fa"
  log "$name: $(paste -sd, "$ROOT/input/$name.haplotypes.txt"), $(wc -l < "$ROOT/input/$name.contigs.txt") contigs, $(awk '{s+=$2} END{print s}' "$ROOT/input/$name.fa.fai") bp"
}
subset 3
subset 9
