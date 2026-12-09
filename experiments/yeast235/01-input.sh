#!/usr/bin/env bash
# Step 1: record the input FASTA (checksum, size, haplotypes) and make the test subsets yeast11, yeast11-cer and yeast50.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
mkdir -p "$ROOT/input"
ln -sf "$YEAST_FA" "$ROOT/input/yeast.fa"
ln -sf "$YEAST_FA.fai" "$ROOT/input/yeast.fa.fai"
sha256sum "$YEAST_FA" | tee "$ROOT/input/yeast.fa.sha256"
awk '{n++; bp+=$2} END{print "contigs", n, "bp", bp}' "$YEAST_FA.fai" | tee "$ROOT/input/yeast.stats.txt"
cut -f1 "$YEAST_FA.fai" | awk -F'#' '{print $1"#"$2}' | sort -u > "$ROOT/input/haplotypes.txt"
log "haplotypes: $(wc -l < "$ROOT/input/haplotypes.txt")"
# yeast11, the quick check, fixed by name: S. cerevisiae S288C#0, ABA#0, AIC#0, CIH#1 (1, 6 and 3 CUP1 copies on
# yeast7, 2026-12-06), AIS#1 and AIS#2 (the two haplotypes of MC9, one of which carries chrVI and most of chrVII from
# S. kudriavzevii, ScRAP 2023), and the outgroups S. kudriavzevii CR85#0, IFO1802#0, ZP591#0 and S. paradoxus
# CBS432#0, YPS138#0 (ScRAP Supp. Table 4), the positive control for introgression analyses.
# yeast50, the realistic check: S288C#0 plus 49 random haplotypes, SGDref#0 excluded as a second copy of S288C,
# draws with Python random.seed(42). yeast235 is the final run only.
draw() { python3 -c 'import random, sys; h = sys.stdin.read().split(); random.seed(42); print("\n".join(sorted(random.sample(h, int(sys.argv[1])))))' "$1"; }
others=$(grep -v -E '^(S288C|SGDref)#' "$ROOT/input/haplotypes.txt")
first8=$(echo "$others" | draw 8)
printf '%s\n' S288C#0 ABA#0 AIC#0 CIH#1 AIS#1 AIS#2 CR85#0 IFO1802#0 ZP591#0 CBS432#0 YPS138#0 > "$ROOT/input/yeast11.haplotypes.txt"
{ echo 'S288C#0'; echo "$first8"; echo "$others" | grep -v -x -F -f <(echo "$first8") | draw 41; } > "$ROOT/input/yeast50.haplotypes.txt"
for sub in yeast11 yeast50; do
  n=$(sort -u "$ROOT/input/$sub.haplotypes.txt" | wc -l)
  [ "$n" -eq "${sub#yeast}" ] || { log "$sub: expected ${sub#yeast} haplotypes, got $n"; exit 1; }
  awk -F'\t' 'NR==FNR {keep[$1]; next} {split($1, f, "#"); if ((f[1] "#" f[2]) in keep) print $1}' "$ROOT/input/$sub.haplotypes.txt" "$YEAST_FA.fai" > "$ROOT/input/$sub.contigs.txt"
  samtools faidx "$YEAST_FA" -r "$ROOT/input/$sub.contigs.txt" > "$ROOT/input/$sub.fa"
  samtools faidx "$ROOT/input/$sub.fa"
  log "$sub: $(paste -sd, "$ROOT/input/$sub.haplotypes.txt"), $(wc -l < "$ROOT/input/$sub.contigs.txt") contigs, $(awk '{s+=$2} END{print s}' "$ROOT/input/$sub.fa.fai") bp"
done
# yeast11-cer, the syng input (user 2026-12-08): the 6 S. cerevisiae haplotypes of yeast11, because syng with default
# parameters does not reach sequences at 87% identity (S. paradoxus). Aligners keep all of yeast11.
head -6 "$ROOT/input/yeast11.haplotypes.txt" > "$ROOT/input/yeast11-cer.haplotypes.txt"
awk -F'\t' 'NR==FNR {keep[$1]; next} {split($1, f, "#"); if ((f[1] "#" f[2]) in keep) print $1}' "$ROOT/input/yeast11-cer.haplotypes.txt" "$YEAST_FA.fai" > "$ROOT/input/yeast11-cer.contigs.txt"
samtools faidx "$YEAST_FA" -r "$ROOT/input/yeast11-cer.contigs.txt" > "$ROOT/input/yeast11-cer.fa"
samtools faidx "$ROOT/input/yeast11-cer.fa"
log "yeast11-cer: $(paste -sd, "$ROOT/input/yeast11-cer.haplotypes.txt"), $(wc -l < "$ROOT/input/yeast11-cer.contigs.txt") contigs, $(awk '{s+=$2} END{print s}' "$ROOT/input/yeast11-cer.fa.fai") bp"
# yeast142, the paper dataset (user 2026-12-09): the 142 ScRAP strains (Supp. Table 1 standardized names, all phased
# haplotypes) plus the 23 outgroup Saccharomyces samples of the ScRAP tree, needed for introgressions; drops the two
# non-ScRAP S. cerevisiae AAA and YGL3210.
awk -F'#' 'NR==FNR {keep[$1]; next} ($1 in keep)' <(cat "$(dirname "$0")/scrap142.strains.txt" "$(dirname "$0")/outgroups23.samples.txt") "$ROOT/input/haplotypes.txt" > "$ROOT/input/yeast142.haplotypes.txt"
n=$(wc -l < "$ROOT/input/yeast142.haplotypes.txt")
[ "$n" -eq 233 ] || { log "yeast142: expected 233 haplotypes (210 ScRAP + 23 outgroups), got $n"; exit 1; }
awk -F'\t' 'NR==FNR {keep[$1]; next} {split($1, f, "#"); if ((f[1] "#" f[2]) in keep) print $1}' "$ROOT/input/yeast142.haplotypes.txt" "$YEAST_FA.fai" > "$ROOT/input/yeast142.contigs.txt"
samtools faidx "$YEAST_FA" -r "$ROOT/input/yeast142.contigs.txt" > "$ROOT/input/yeast142.fa"
samtools faidx "$ROOT/input/yeast142.fa"
log "yeast142: $n haplotypes, $(wc -l < "$ROOT/input/yeast142.contigs.txt") contigs, $(awk '{s+=$2} END{print s}' "$ROOT/input/yeast142.fa.fai") bp"
