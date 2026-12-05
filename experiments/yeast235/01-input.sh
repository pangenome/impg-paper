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
# Nested subsets yeast5 < yeast9 < yeast50 < yeast235, all with the reference S288C#0, SGDref#0 excluded as a second
# copy of S288C, draws with Python random.seed(42). yeast9: S288C#0 plus 8 random haplotypes (9 is the smallest set
# where giant:0.99 and tree:5:2:0.05 can select fewer pairs than all pairs). yeast5: S288C#0 plus 4 random of
# those 8. yeast50: yeast9 plus 41 random of the remaining haplotypes. yeast5 and yeast9 are quick checks,
# yeast50 is the realistic check, yeast235 is used only for the final run.
draw() { python3 -c 'import random, sys; h = sys.stdin.read().split(); random.seed(42); print("\n".join(sorted(random.sample(h, int(sys.argv[1])))))' "$1"; }
others=$(grep -v -E '^(S288C|SGDref)#' "$ROOT/input/haplotypes.txt")
{ echo 'S288C#0'; echo "$others" | draw 8; } > "$ROOT/input/yeast9.haplotypes.txt"
{ echo 'S288C#0'; grep -v -x 'S288C#0' "$ROOT/input/yeast9.haplotypes.txt" | draw 4; } > "$ROOT/input/yeast5.haplotypes.txt"
{ cat "$ROOT/input/yeast9.haplotypes.txt"; echo "$others" | grep -v -x -F -f "$ROOT/input/yeast9.haplotypes.txt" | draw 41; } > "$ROOT/input/yeast50.haplotypes.txt"
for sub in yeast5 yeast9 yeast50; do
  n=$(sort -u "$ROOT/input/$sub.haplotypes.txt" | wc -l)
  [ "$n" -eq "${sub#yeast}" ] || { log "$sub: expected ${sub#yeast} haplotypes, got $n"; exit 1; }
  awk -F'\t' 'NR==FNR {keep[$1]; next} {split($1, f, "#"); if ((f[1] "#" f[2]) in keep) print $1}' "$ROOT/input/$sub.haplotypes.txt" "$YEAST_FA.fai" > "$ROOT/input/$sub.contigs.txt"
  samtools faidx "$YEAST_FA" -r "$ROOT/input/$sub.contigs.txt" > "$ROOT/input/$sub.fa"
  samtools faidx "$ROOT/input/$sub.fa"
  log "$sub: $(paste -sd, "$ROOT/input/$sub.haplotypes.txt"), $(wc -l < "$ROOT/input/$sub.contigs.txt") contigs, $(awk '{s+=$2} END{print s}' "$ROOT/input/$sub.fa.fai") bp"
done
