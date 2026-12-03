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
# Test subset yeast9: the reference S288C#0 plus 8 haplotypes drawn at random (Python random.seed(42)) from the
# others, SGDref#0 excluded as a second copy of S288C. 9 is the smallest set where giant:0.99 (tree:2:1:0.01) and
# tree:5:2:0.05 can select fewer haplotype pairs than all pairs (5 nearest + 2 farthest < 8 others).
{ echo 'S288C#0'; grep -v -E '^(S288C|SGDref)#' "$ROOT/input/haplotypes.txt" \
    | python3 -c 'import random, sys; h = sys.stdin.read().split(); random.seed(42); print("\n".join(sorted(random.sample(h, 8))))'; } > "$ROOT/input/yeast9.haplotypes.txt"
cut -f1 "$YEAST_FA.fai" | grep -F -f <(sed 's/$/#/' "$ROOT/input/yeast9.haplotypes.txt") > "$ROOT/input/yeast9.contigs.txt"
samtools faidx "$YEAST_FA" -r "$ROOT/input/yeast9.contigs.txt" > "$ROOT/input/yeast9.fa"
samtools faidx "$ROOT/input/yeast9.fa"
log "yeast9: $(paste -sd, "$ROOT/input/yeast9.haplotypes.txt"), $(wc -l < "$ROOT/input/yeast9.contigs.txt") contigs, $(awk '{s+=$2} END{print s}' "$ROOT/input/yeast9.fa.fai") bp"
