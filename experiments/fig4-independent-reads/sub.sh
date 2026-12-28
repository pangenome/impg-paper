#!/usr/bin/env bash
# Depth control: the first 6,462,037 pairs of ERR1309301 (1,305,331,474 bp at 2x101, the bp of the ScRAP CIH run ERR8603902).
# Separates read depth from the reuse of the assembly's own reads. lambda01. Usage: sub.sh   (called by run.sh)
set -euxo pipefail
source "$(dirname "$0")/../yeast235/config.sh"
N=6462037; s=sra.CIH.sub; O=$ROOT/analysis/yeast12/fig4-indep
[ ! -s "$O/$s.readstats.tsv" ] || { log "$s: reads exist, $(paste -sd' ' "$O/$s.readstats.tsv") (reads, bp)"; exit 0; }
{ zcat "$ROOT/reads/ERR1309301_1.fastq.gz" | awk -v m=$((4 * N)) 'NR <= m'; zcat "$ROOT/reads/ERR1309301_2.fastq.gz" | awk -v m=$((4 * N)) 'NR <= m'; } | gzip -1 > "$O/$s.fq.gz"
zcat "$O/$s.fq.gz" | awk 'NR % 4 == 2 {n++; bp += length($0)} END {print n "\t" bp}' > "$O/$s.readstats.tsv"
log "$s: $(paste -sd' ' "$O/$s.readstats.tsv") (reads, bp), ScRAP ERR8603902: $(paste -sd' ' "$O/ctl.CIH-ScRAP.readstats.tsv")"
