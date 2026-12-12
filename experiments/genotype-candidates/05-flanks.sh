#!/usr/bin/env bash
# COSIGT's flank test for one region, reproduced outside COSIGT with its own inputs and commands (rules/impg.smk
# impg_project_batches): impg 0.3.3 query (COSIGT container) of the region on the per-chromosome minimap2 PAF and impg index
# of the COSIGT all-regions run, flagger blacklist removal, bedtools sort, and COSIGT's bedpe_merge_filter.sh (merge within
# 200 kb, keep a contig whose merged block covers both 1 kb flanks). Prints every contig's merged blocks with the flanks
# they cover, and the contigs that pass. Reads COSIGT files only; writes to OUT_DIR.
# Usage: 05-flanks.sh CHR START END OUT_DIR   (lambda01)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
C=$1; S=$2; E=$3; O=$4
G=$ROOT/ci-tmp/genotype-check
R=$G/cosigt-runs/all/results
SMK=$G/cosigt/cosigt_smk
IMPG033=$SMK/.snakemake/singularity/469a7c6e995f07af22004e073cba0d4d.simg   # docker://davidebolo1993/impg:0.3.3
export PATH=$TOOLS:$PATH
r=${C}_${S}_${E}; mkdir -p "$O"
printf 'S288C#0#%s\t%s\t%s\n' "$C" "$S" "$E" > "$O/$r.bed"
apptainer exec -B "$G" -B "$O" "$IMPG033" impg query -p "$R/minimap2/$C/$C.paf.gz" -i "$R/impg/$C/$C.paf.gz.impg" -b "$O/$r.bed" > "$O/$r.bedpe"
bedtools intersect -a "$O/$r.bedpe" -b "$R/metadata/flagger/flagger_blacklist.bed" -v -wa | bedtools sort -i - > "$O/$r.noblck.bedpe"
bash "$SMK/workflow/scripts/bedpe_merge_filter.sh" "$O/$r.noblck.bedpe" 200000 "$r" 1000 > "$O/$r.filtered.bedpe"
# the same merge without the flank filter, to see what each contig covers
awk -v d=200000 -v ts="$S" -v te="$E" 'BEGIN {OFS = "\t"}
  function out() { if (q != "") print q, qs, qe, t, tss, tee, (tss <= ts && tee >= ts + 1000) ? "left_ok" : "left_FAIL", (tss <= te - 1000 && tee >= te) ? "right_ok" : "right_FAIL" }
  { if ($1 == q && $4 == t && $2 <= qe + d) { qs = qs < $2 ? qs : $2; qe = qe > $3 ? qe : $3; tss = tss < $5 ? tss : $5; tee = tee > $6 ? tee : $6 }
    else { out(); q = $1; qs = $2; qe = $3; t = $4; tss = $5; tee = $6 } }
  END { out() }' "$O/$r.noblck.bedpe" > "$O/$r.merged.tsv"
log "$r: $(wc -l < "$O/$r.bedpe") projected blocks, $(wc -l < "$O/$r.noblck.bedpe") after the blacklist, $(wc -l < "$O/$r.filtered.bedpe") contigs pass both flanks: $(cut -f1 "$O/$r.filtered.bedpe" | paste -sd,)"
cat "$O/$r.merged.tsv" >&2
