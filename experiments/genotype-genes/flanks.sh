#!/usr/bin/env bash
# COSIGT's region test, reproduced in batch (COSIGT 4b345e6 rules/impg.smk impg_project_batches): impg 0.3.3 query (COSIGT's
# container) of every region on COSIGT's per-chromosome minimap2 PAF and impg index (made by the genotype-check all-regions
# run; they do not depend on the regions), bedtools sort, and COSIGT's bedpe_merge_filter.sh (blocks merged within 200 kb,
# a contig kept if its merged block covers both 1 kb flanks). COSIGT's flagger blacklist is empty (0 lines), so its
# bedtools intersect -v step is a no-op and is left out. A region with 0 passing contigs is one COSIGT cannot build
# (bedtools_getfasta writes an empty FASTA and samtools faidx fails).
# Usage: flanks.sh REGIONS.bed OUT.tsv   (plain chromosome names; writes region, n_pass, passing contigs)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
BED=$1; OUT=$2
R=$G/cosigt-runs/all/results
IM=$G/cosigt/cosigt_smk/.snakemake/singularity/469a7c6e995f07af22004e073cba0d4d.simg   # docker://davidebolo1993/impg:0.3.3
[ "$(wc -l < "$R/metadata/flagger/flagger_blacklist.bed")" = 0 ] || { log "flagger blacklist is not empty: this script leaves it out"; exit 1; }
T=$(mktemp -d -p "$W"); export PATH=$TOOLS:$PATH
log "start flank test of $BED ($(wc -l < "$BED") regions)"
printf 'region\tn_pass\tcontigs\n' > "$OUT"
for c in $(cut -f1 "$BED" | sort -u); do
  awk -v c="$c" -v OFS='\t' '$1 == c {print "S288C#0#" $1, $2, $3, $1 "_" $2 "_" $3}' "$BED" > "$T/$c.bed"
  apptainer exec -B "$G" -B "$T" "$IM" impg query -p "$R/minimap2/$c/$c.paf.gz" -i "$R/impg/$c/$c.paf.gz.impg" -b "$T/$c.bed" > "$T/$c.bedpe" 2> "$T/$c.log"
  cut -f4 "$T/$c.bed" | while read -r r; do
    awk -v r="$r" '$7 == r' "$T/$c.bedpe" | bedtools sort -i - | bash "$G/cosigt/cosigt_smk/workflow/scripts/bedpe_merge_filter.sh" - 200000 "$r" 1000 > "$T/$r.pass"
    printf '%s\t%s\t%s\n' "$r" "$(wc -l < "$T/$r.pass")" "$(cut -f1 "$T/$r.pass" | sort | paste -sd,)" >> "$OUT"
  done
  log "$c: $(wc -l < "$T/$c.bed") regions, $(wc -l < "$T/$c.bedpe") projected blocks"
done
log "end flank test: $(tail -n +2 "$OUT" | wc -l) regions, $(awk -F'\t' 'NR > 1 && $2 == 0' "$OUT" | wc -l) with 0 passing contigs (COSIGT cannot build), pass-count histogram $(tail -n +2 "$OUT" | cut -f2 | sort -n | uniq -c | awk '{print $2 ":" $1}' | paste -sd' ')"
rm -r "$T"
