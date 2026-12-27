#!/usr/bin/env bash
# Step 5, Fig. 2 and Fig. 3c: region projection on every input of a subset (12 alignment sets and the SYNG index),
# plus the 100 kb tiles of the reference haplotype for the recall of sparse alignment sets and of SYNG (Supp. Fig. S1c).
# Usage: 05-region.sh SUB
# Candidate regions (user 2026-12-06: CUP1, ENA, ASP3, MAL1; plus ACT1, a single-copy gene): span of the SGD R64 genes
# placed on REF_HAP by sequence, plus 5 kb per side. Per input and region: query -d 0 (BED, PAF), -d 25k (SYNG 10k), the same with -x,
# refine, similarity (and PCA), query -o gfa, gfa2vcf. SYNG supports only query (impg d98a430: refine, similarity and
# -o paf on a .syng index exit 1), so those three are skipped for SYNG. Copy counts come from count_copies.py
# (approximate match to the R64 gene, independent of impg); the CUP1 30-mer REF_HAP chrVIII:213043-213072 is counted
# exactly on both strands in every haplotype.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SUB=$1
A=$ROOT/analysis/$SUB
R=$A/region
FA=$ROOT/input/$SUB.fa
SFA=$ROOT/input/$SUB-cer.fa
SYNG=$ROOT/syng/$SUB-cer/$SUB-cer.syng
SGD=$ROOT/ref/sgd/saccharomyces_cerevisiae.gff.gz
FLANK=5000
D_ALN=25k; D_SYNG=10k  # merge distance per input (experiments/syng-vs-paf-settings, region5)
GENES=CUP1-1,CUP1-2,ENA1,ENA2,ENA5,ASP3-1,ASP3-2,ASP3-3,ASP3-4,MAL11,MAL12,MAL13,ACT1
COPY_GENES="CUP1-1 ENA1 ASP3-1 MAL11 MAL12 MAL13 ACT1"
mkdir -p "$R" "$(dirname "$SGD")"
log "start 05-region: subset $SUB, sequences $FA, SYNG $SYNG on $SFA, impg $IMPG, flank $FLANK, merge distance $D_ALN (alignments) and $D_SYNG (SYNG), genes $GENES"
[ -s "$A/inputs.tsv" ] || { log "missing $A/inputs.tsv: run 03-index.sh first"; exit 1; }

# 1. SGD R64 annotation (genes and chromosome sequences in one file), downloaded once
[ -s "$SGD" ] || curl -fsS --retry 5 -o "$SGD" http://sgd-archive.yeastgenome.org/curation/chromosomal_feature/saccharomyces_cerevisiae.gff.gz
log "SGD GFF $SGD: md5 $(md5sum "$SGD" | cut -d' ' -f1), $(zcat "$SGD" | grep -m2 -E '^#!(assembly|date-produced)' | paste -sd' ')"

# 2. genes on REF_HAP, copies in every haplotype, CUP1 30-mer
python3 -I "$HERE/place_genes.py" "$SGD" "$FA" "$REF_HAP#" "$GENES" "$R/genes.tsv" 2> "$R/genes.log"
mkdir -p "$R/copies"
printf '%s\n' $COPY_GENES | xargs -P 7 -I{} sh -c "python3 -I '$HERE/count_copies.py' '$SGD' '$FA' {} 0.80 '$R/copies/{}.tsv' 2> '$R/copies/{}.log'"
awk 'FNR > 1 || NR == 1' $(printf "$R/copies/%s.tsv " $COPY_GENES) > "$R/copies.tsv"
log "copies (identity >= 0.80) per gene and haplotype: $(awk -F'\t' 'NR > 1 {split($3, a, "#"); n[$1 " " a[1] "#" a[2]]++} END {for (k in n) printf "%s=%d; ", k, n[k]}' "$R/copies.tsv")"
K30=$(samtools faidx "$FA" "$REF_HAP#chrVIII:213043-213072" | tail -n +2 | tr -d '\n' | tr a-z A-Z)
python3 -I - "$FA" "$K30" > "$R/cup1.30mer.tsv" <<'EOF'
import sys, collections
fa, k = sys.argv[1], sys.argv[2]
rc = k[::-1].translate(str.maketrans('ACGT', 'TGCA'))
n, name, seq = collections.Counter(), None, []
def count(name, s):
    h = '#'.join(name.split('#')[:2])
    for x in (k, rc):
        i = s.find(x)
        while i != -1:
            n[h] += 1; i = s.find(x, i + 1)
    n.setdefault(h, 0)
for line in open(fa):
    if line.startswith('>'):
        if name: count(name, ''.join(seq).upper())
        name, seq = line[1:].split()[0], []
    else: seq.append(line.strip())
count(name, ''.join(seq).upper())
print('haplotype\tcup1_30mer\tcount_both_strands')
for h, c in n.items(): print(f'{h}\t{k}\t{c}')
EOF
log "CUP1 30-mer $K30 per haplotype: $(tail -n +2 "$R/cup1.30mer.tsv" | cut -f1,3 | tr '\t' '=' | paste -sd' ')"

# 3. candidate regions (gene span + FLANK, clipped to the contig) and 100 kb tiles of the nuclear REF_HAP chromosomes
awk -F'\t' -v F=$FLANK 'BEGIN {
    split("CUP1:CUP1-1,CUP1-2 ENA:ENA1,ENA2,ENA5 ASP3:ASP3-1,ASP3-2,ASP3-3,ASP3-4 MAL1:MAL11,MAL12,MAL13 ACT1:ACT1", c, " ")
    for (i in c) { split(c[i], p, ":"); n = split(p[2], g, ","); for (j = 1; j <= n; j++) cl[g[j]] = p[1] } }
  NR == FNR { len[$1] = $2; next }
  FNR > 1 && ($1 in cl) { k = cl[$1]; ctg[k] = $7
    if (!(k in s) || $8 < s[k]) s[k] = $8
    if (!(k in e) || $9 > e[k]) e[k] = $9 }
  END { for (k in s) { a = s[k] - F; b = e[k] + F; if (a < 0) a = 0; if (b > len[ctg[k]]) b = len[ctg[k]]
    print ctg[k] "\t" a "\t" b "\t" k "\t" s[k] "\t" e[k] } }' "$FA.fai" "$R/genes.tsv" | sort -k4,4 > "$R/candidates.bed"
cat "$R/candidates.bed" >&2
[ "$(wc -l < "$R/candidates.bed")" -eq 5 ]
awk -F'\t' -v h="$REF_HAP#" 'index($1, h) == 1 && $1 !~ /#chrMT$/ { for (s = 0; s < $2; s += 100000) print $1 "\t" s "\t" (s + 100000 < $2 ? s + 100000 : $2) }' "$FA.fai" > "$R/tiles.bed"
log "$(wc -l < "$R/tiles.bed") tiles of 100 kb on $REF_HAP, $(awk '{s += $3 - $2} END {print s}' "$R/tiles.bed") bp"

# 4. every input: alignment sets (label, file, index) and SYNG
vcf_failed=()
{ cat "$A/inputs.tsv"; printf 'syng\t%s\tNA\n' "$SYNG"; } > "$R/inputs.tsv"
while IFS=$'\t' read -r label file idx <&4; do
  O=$R/$label; mkdir -p "$O"; T=$A/steps.tsv; n=region.$label
  if [ "$label" = syng ]; then src=(-a "$file" --sequence-files "$SFA" --syng-max-chain-gap "$SYNG_MAX_CHAIN_GAP"); seqs=$SFA; D=$D_SYNG
  else src=(-a "$file" -i "$idx" --sequence-files "$FA"); seqs=$FA; D=$D_ALN; fi
  log "== input $label: ${src[*]}"
  while IFS=$'\t' read -r ctg a b name gs ge <&5; do
    r="$ctg:$a-$b"; p=$O/$name
    timed "$T" "$n.$name.query.d0" "$IMPG" query "${src[@]}" -r "$r" -d 0 -o bed -t "$THREADS" > "$p.d0.bed" 2> "$p.d0.bed.log"
    timed "$T" "$n.$name.query.d$D" "$IMPG" query "${src[@]}" -r "$r" -d "$D" -o bed -t "$THREADS" > "$p.bed" 2> "$p.bed.log"
    timed "$T" "$n.$name.query.x" "$IMPG" query "${src[@]}" -r "$r" -d "$D" -x -o bed -t "$THREADS" > "$p.x.bed" 2> "$p.x.bed.log"
    timed "$T" "$n.$name.query.gfa" "$IMPG" query "${src[@]}" -r "$r" -d "$D" -o gfa --deterministic --force-large-region -O "$p" -t "$THREADS" > "$p.gfa.log" 2>&1
    refpath=$(awk -F'\t' -v h="$REF_HAP#" '$1 == "P" && index($2, h) == 1 {print $2; exit}' "$p.gfa")
    [ -n "$refpath" ] || { log "$label $name: no $REF_HAP path in $p.gfa"; exit 1; }
    # impg d98a430 gfa2vcf exits 1 on a site with mixed variant types: logged, counted, and the script exits 1 at the end
    timed "$T" "$n.$name.gfa2vcf" "$IMPG" gfa2vcf -g "$p.gfa" -r "$refpath" -o "$p.vcf" -t "$THREADS" > "$p.vcf.log" 2>&1 \
      || { vcf_failed+=("$label.$name"); log "$label $name: gfa2vcf failed: $(grep ERROR "$p.vcf.log" | tail -1)"; }
    if [ "$label" != syng ]; then
      timed "$T" "$n.$name.query.d0.paf" "$IMPG" query "${src[@]}" -r "$r" -d 0 -o paf -t "$THREADS" > "$p.d0.paf" 2> "$p.d0.paf.log"
      timed "$T" "$n.$name.refine" "$IMPG" refine "${src[@]}" -r "$r" -d "$D" --pansn-mode haplotype --support-output "$p.refine.support.bed" -t "$THREADS" > "$p.refine.tsv" 2> "$p.refine.log"
      # Fig. 2e: the haplotypes that span both ends before the refinement, and the alignments of the region with 3 kb on each side
      "$IMPG" refine "${src[@]}" -r "$r" -d "$D" --max-extension 0 --pansn-mode haplotype --support-output "$p.refine.before.bed" -t "$THREADS" > "$p.refine.before.tsv" 2> "$p.refine.before.log"
      "$IMPG" query "${src[@]}" -r "$ctg:$((a > 3000 ? a - 3000 : 0))-$((b + 3000))" -d 0 -o paf -t "$THREADS" 2> "$p.refine.pieces.log" | cut -f1-11 > "$p.refine.pieces.paf"
      timed "$T" "$n.$name.similarity" "$IMPG" similarity "${src[@]}" -r "$r" -d "$D" --gfa-engine poa --delim '#' --delim-pos 2 -t "$THREADS" > "$p.similarity.tsv" 2> "$p.similarity.log"
      timed "$T" "$n.$name.pca" "$IMPG" similarity "${src[@]}" -r "$r" -d "$D" --gfa-engine poa --delim '#' --delim-pos 2 --pca -t "$THREADS" > "$p.pca.tsv" 2> "$p.pca.log"
    fi
    log "$label $name $r: $(wc -l < "$p.d0.bed") intervals at -d 0, $(wc -l < "$p.bed") at -d $D, $(wc -l < "$p.x.bed") with -x; GFA $(grep -c '^S' "$p.gfa") segments, VCF $([ -s "$p.vcf" ] && grep -vc '^#' "$p.vcf" || echo none) records on $refpath"
  done 5< "$R/candidates.bed"
  for m in 1 2 3; do
    timed "$T" "$n.tiles.x.m$m" "$IMPG" query "${src[@]}" -b "$R/tiles.bed" -d 0 -x -m $m -o bed -t "$THREADS" > "$O/tiles.x.m$m.bed" 2> "$O/tiles.x.m$m.log"
    log "$label tiles -x -m $m: $(wc -l < "$O/tiles.x.m$m.bed") rows, $(awk '{s += $3 - $2} END {print s + 0}' "$O/tiles.x.m$m.bed") bp"
  done
done 4< "$R/inputs.tsv"
python3 -I "$HERE/region_summary.py" "$R" "$ROOT/input/$SUB.species.tsv" "$REF_HAP"
log "end 05-region: gfa2vcf failed on ${#vcf_failed[@]} region graphs: ${vcf_failed[*]:-none}"
[ ${#vcf_failed[@]} -eq 0 ]
