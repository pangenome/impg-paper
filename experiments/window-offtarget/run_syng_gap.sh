#!/usr/bin/env bash
# Query the 129 S288C#0 100 kb tiles of yeast11 with syng at several --syng-max-chain-gap values (seed filter off, as in the fraction-0 runs of experiments/syng-seed-filter).
# Usage: run_syng_gap.sh WORKDIR OUTDIR GAP...
set -euxo pipefail
W=$1; O=$2; shift 2
I=$W/impg-9f45c01/target/release/impg
for g in "$@"; do
  mkdir -p "$O/gap$g"
  echo "[$(date -Is)] start gap $g"
  awk -F'\t' '$5=="tile"{print NR-1"\t"$1}' "$W/a/windows.tsv" | xargs -P 12 -L 1 bash -c \
    "$I query -a $W/data/yeast11.syng -r \"\$1\" -o bed -d 0 --sequence-files $W/data/yeast11.fa -t 1 --syng-seed-drop-top-fraction 0 --syng-max-chain-gap $g > $O/gap$g/\$0.bed 2> $O/gap$g/\$0.err"
  echo "[$(date -Is)] end gap $g: $(ls "$O/gap$g"/*.bed | wc -l) windows, $(cat "$O/gap$g"/*.bed | wc -l) rows"
done
