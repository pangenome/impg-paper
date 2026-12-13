#!/usr/bin/env bash
# Strict comparison of the impg (gfa2vcf) and PGGB (vg deconstruct) VCFs of one region, for yeast235/06-graph.sh:
# 01-normalize.sh (split, trim = bcftools norm -f, strict = vcfwave + bcftools norm -f, PGGB top level), 02-truth.sh
# (minimap2 -x asm20 calls per haplotype), 03-hapeval.sh (rtg vcfeval per haplotype: impg vs PGGB, each vs minimap2).
# Usage: strict-compare.sh IMPG.vcf IMPG.gfa PGGB.vcf PGGB.gfa SEQS.fa.gz REF_PATH OUTDIR
# SEQS.fa.gz: the bgzipped FASTA (with .fai and .gzi) that both graphs were built from. TOOLS (env): directory with
# bcftools, vcfwave, rtg, minimap2, samtools, bedtools, bgzip, tabix (default: the guix profile of yeast235/config.sh).
# Writes OUTDIR/strict.tsv: level (split, trim, strict: site-level; pi, ti, tp: haplotype-aware), type, and counts.
set -euxo pipefail
export TZ=MST7   # MST (UTC-7)
[ $# -eq 7 ] || { echo "usage: $0 IMPG.vcf IMPG.gfa PGGB.vcf PGGB.gfa SEQS.fa.gz REF_PATH OUTDIR" >&2; exit 1; }
X=$(dirname "$(readlink -f "$0")")
O=$(readlink -f "$7"); mkdir -p "$O/in" "$O/logs"
export VCFWAVE_OPTS=${VCFWAVE_OPTS--p 0,19,39,3,39,3}   # the default of 01-normalize.sh
export VCFWAVE=${VCFWAVE:-/scratch/guarracino/tmp/impg-paper/indels/bin/vcflib-b6f022c/build/vcfwave}   # the default of 01-normalize.sh
echo "[$(date '+%F %T %Z')] start strict-compare: vcfwave $VCFWAVE, options '$VCFWAVE_OPTS', impg $1 $2, PGGB $3 $4, sequences $5, reference $6, output $O" >&2
ln -sf "$(readlink -f "$1")" "$O/in/impg.vcf"; ln -sf "$(readlink -f "$2")" "$O/in/impg.gfa"
ln -sf "$(readlink -f "$3")" "$O/in/pggb.final.S288C.vcf"; ln -sf "$(readlink -f "$4")" "$O/in/pggb.final.gfa"
for s in '' .fai .gzi; do [ -s "$5$s" ] || { echo "missing $5$s" >&2; exit 1; }; ln -sf "$(readlink -f "$5$s")" "$O/in/chrV.fa.gz$s"; done
export D=$O REFP=$6
for s in 01-normalize 02-truth 03-hapeval; do
  bash "$X/$s.sh" > "$O/logs/$s.log" 2>&1 || { echo "$s failed, see $O/logs/$s.log" >&2; exit 1; }
done
{ printf 'level\ttype\timpg\tpggb\tshared\tonly_impg\tonly_pggb\tshared_of_impg\tshared_of_pggb\n'
  for l in split trim strict; do tail -n +2 "$O/norm/cmp.$l.tsv" | sed "s/^/$l\t/"; done
  printf 'level\ttype\tbase_tp\tcall_tp\tfp\tfn\tprecision\trecall\n'
  tail -n +2 "$O/hap/eval.summary.tsv" | grep -v '^ti[fp]\|^tpf'; } > "$O/strict.tsv"
cat "$O/strict.tsv" >&2
echo "[$(date '+%F %T %Z')] end strict-compare" >&2
