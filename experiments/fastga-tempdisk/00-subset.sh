#!/usr/bin/env bash
# 48 of the 176 haplotypes of scrap135-outgroups.fa, species in proportion to the 176 (largest remainder of 48 x share):
# 43 S. cerevisiae (S288C#0, the reference of the S. kudriavzevii coverage, plus 42 drawn), 3 S. paradoxus, 1 S. eubayanus,
# 1 S. kudriavzevii; 0 S. arboricola, S. mikatae, S. uvarum (1 of 176 each, 0.27 of 48). Draws use a fixed seeded order.
# Writes $W/input/sub48.{fa,fa.fai,species.tsv,haplotypes.tsv}. Usage: 00-subset.sh   (on lambda01)
source "$(dirname "$0")/config.sh"
I=$W/input; mkdir -p "$I"
rnd() { openssl enc -aes-256-ctr -pass pass:fastga-tempdisk -nosalt < /dev/zero 2> /dev/null; }
pick() { awk -F'\t' -v s="$1" '$2 == s {print $1}' "$SPECIES" | grep -vx 'S288C#0' | shuf --random-source=<(rnd) | head -n "$2"; }
{ echo 'S288C#0'; pick 'Saccharomyces cerevisiae' 42; pick 'Saccharomyces paradoxus' 3; pick 'Saccharomyces eubayanus' 1; pick 'Saccharomyces kudriavzevii' 1; } > "$I/sub48.haplotypes.txt"
[ "$(sort -u "$I/sub48.haplotypes.txt" | wc -l)" -eq $N ]
awk -F'\t' 'NR == FNR {k[$1]; next} $1 in k' "$I/sub48.haplotypes.txt" "$SPECIES" > "$I/sub48.species.tsv"
awk -F'\t' 'NR == FNR {k[$1]; next} {split($1, a, "#"); if ((a[1] "#" a[2]) in k) print $1}' "$I/sub48.haplotypes.txt" "$SRC.fai" > "$I/sub48.contigs.txt"
samtools faidx "$SRC" -r "$I/sub48.contigs.txt" > "$I/sub48.fa"; samtools faidx "$I/sub48.fa"
{ printf 'haplotype\tspecies\tcontigs\tbp\n'
  awk -F'\t' 'NR == FNR {sp[$1] = $2; o[++n] = $1; next} {split($1, a, "#"); h = a[1] "#" a[2]; c[h]++; b[h] += $2}
    END {for (i = 1; i <= n; i++) print o[i] "\t" sp[o[i]] "\t" c[o[i]] "\t" b[o[i]]}' "$I/sub48.species.tsv" "$I/sub48.fa.fai"; } > "$I/sub48.haplotypes.tsv"
log "sub48: $(wc -l < "$I/sub48.fa.fai") contigs, $(awk '{s += $2} END {print s}' "$I/sub48.fa.fai") bp, species: $(cut -f2 "$I/sub48.species.tsv" | sort | uniq -c | tr -s ' ' | paste -sd,)"
[ "$(cut -f2 "$I/sub48.species.tsv" | sort | uniq -c | awk '{print $1}' | paste -sd,)" = 43,1,1,3 ]
