#!/usr/bin/env bash
# Human spanning precision and recall and bp recall on odd (rule chosen there) and even (holdout) chromosomes, from tables/human.regions.tsv.gz.
# Usage: 18-human-halves.sh   (writes $W/tables/human.halves.tsv)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
zcat $W/tables/human.regions.tsv.gz | awk -F'\t' -v OFS='\t' 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
  {split($2, x, "_"); h = substr(x[1], 4) % 2 ? "odd" : "even"; for (j = 1; j <= 2; j++) {k = $1 OFS (j == 1 ? h : h ":" $3); n[k]++
   T[k] += $c["truth_span"]; C[k] += $c["call_span"]; P[k] += $c["tp"]; B[k] += $c["truth_bp"]; O[k] += $c["overlap_bp"]}}
  END {print "setting", "half", "regions", "truth_span", "tp", "precision", "recall", "bp_recall"
       for (k in n) print k, n[k], T[k], P[k], sprintf("%.4f", P[k] / C[k]), sprintf("%.4f", P[k] / T[k]), sprintf("%.4f", O[k] / B[k])}' | sort > $W/tables/human.halves.tsv
