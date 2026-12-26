#!/usr/bin/env bash
# Bases of all sequences per number of samples with a homolog, with impg depth -b (region mode), one run per haplotype.
# Region mode counts every homolog of a base. The default mode of impg depth joins neighbor intervals of different depth
# (--merge-tolerance 0.05) and reports each base once, without the homologs of earlier rows (experiments/depth-check).
# Usage: depth_classes.sh IMPG PAF INDEX FAI OUT.tsv JOBS THREADS   (OUT.tsv: depth, bp, samples, total_bp)
set -euxo pipefail
export IMPG=$1 PAF=$2 IDX=$3 T=$7; FAI=$4 OUT=$5 JOBS=$6
D=$(mktemp -d "$OUT.XXXXXX")
cut -f1,6 "$PAF" | tr '\t' '\n' | sort -u > "$D/names"
# a sequence without alignments is not in the index: its bases have depth 1
awk -F'\t' -v D="$D" 'NR == FNR {a[$1]; next} {split($1, p, "#")} $1 in a {print $1 "\t0\t" $2 > (D "/" p[1] "-" p[2] ".bed"); next} {n += $2} END {print "1\t" n + 0 > (D "/none.sum")}' "$D/names" "$FAI"
ls "$D"/*.bed | xargs -P "$JOBS" -I{} bash -c 'set -euo pipefail; "$IMPG" depth -a "$PAF" -i "$IDX" -b "$1" -t "$T" 2> "$1.log" | awk -F"\t" "!/^#/ {b[\$4] += \$3 - \$2} END {for (d in b) print d \"\t\" b[d]}" > "$1.sum"' _ {}
N=$(cut -d'#' -f1 "$FAI" | sort -u | wc -l); TOT=$(awk -F'\t' '{s += $2} END {print s}' "$FAI")
{ printf 'depth\tbp\tsamples\ttotal_bp\n'; cat "$D"/*.sum | awk -F'\t' -v N="$N" -v T="$TOT" '{b[$1] += $2; s += $2} END {if (s != T) {print "counted " s " bp of " T > "/dev/stderr"; exit 1} for (d in b) print d "\t" b[d] "\t" N "\t" T}' | sort -n; } > "$OUT"
rm -r "$D"
