#!/usr/bin/env bash
# Prints the yeast rows of one half (cer42, all regions) of $W/tables: spanning precision and recall, bp recall and precision, off-chromosome Mb,
# gene-copy recall. Usage: 13-show.sh tuning|holdout [STRATUM]
set -euo pipefail
source "$(dirname "$0")/config.sh"
g=${2:-all}
join -t $'\t' <(awk -F'\t' -v h=$1 -v g=$g '$2 == h && $3 == "cer42" && $4 == "all" && $5 == g {printf "%s\t%s\t%s\t%s\t%s\t%s\t%.2f\n", $1, $17, $18, $19, $20, $21, $16 / 1e6}' $W/tables/yeast.metrics.tsv | sort -t $'\t' -k1,1) \
  <(awk -F'\t' -v h=$1 -v g=$g '$2 == h && $3 == "cer42" && $4 == g {print $1 "\t" $8}' $W/tables/yeast.copies.tsv | sort -t $'\t' -k1,1) \
  | sed '1i setting\tprecision\trecall\tf1\tbp_recall\tbp_precision\toffchr_Mb\tcopy_recall' | column -t
