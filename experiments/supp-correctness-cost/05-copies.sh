#!/usr/bin/env bash
# How many of the returned bases outside the best minimap2 alignment (panel b) lie in other copies of the region. minimap2 keeps only the best alignment of each part of S288C in the truth.
# Here we align each of the 4,031 regions to each of the 42 haplotypes and keep every alignment (-P: no secondary ones, -f 100000: no filter of frequent minimizers). PAF fields 1-12, one file per haplotype.
# Usage: 05-copies.sh   (lambda01, writes $W/copies/ and $W/tables/copies.tsv)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
MM2=/home/guarracino/miniconda3/envs/herro/bin/minimap2; O=$W/copies; mkdir -p $O; echo running > $O.done; trap 'echo $? > $O.done' EXIT
log "start copies: minimap2 $($MM2 --version)"
awk -F'\t' 'NR > 1 && $4 == "holdout" {print $5 "\t" $6 "\t" $7 "\t" $1}' $S/regions/regions.tsv > $O/regions.bed; [ "$(wc -l < $O/regions.bed)" -eq 4031 ]
python3 -I -c 'import sys
q = {p.split("\n", 1)[0].split()[0]: p.split("\n", 1)[1].replace("\n", "") for p in open(sys.argv[1]).read().split(">")[1:]}
for c, s, e, n in (l.rstrip("\n").split("\t") for l in open(sys.argv[2])): print(f">{n}\n{q[c][int(s):int(e)]}")' "$S/hap/S288C#0.fa" $O/regions.bed > $O/regions.fa
awk -F'\t' '$2 == "Saccharomyces cerevisiae" && $1 != "S288C#0" {print $1}' $SPECIES > $O/haps.txt; [ "$(wc -l < $O/haps.txt)" -eq 42 ]
export MM2 S O
taskset -c $CORES nice -n 10 xargs -P 8 -I{} bash -c 'set -euo pipefail; $MM2 -x asm20 -c -P -f 100000 -t 4 "$S/hap/{}.fa" $O/regions.fa 2> "$O/{}.log" | cut -f1-12 > "$O/{}.tmp"; mv "$O/{}.tmp" "$O/{}.paf"' < $O/haps.txt
log "$(ls $O/*.paf | wc -l) files, $(cat $O/*.paf | wc -l) alignments"
taskset -c $CORES nice -n 10 python3 -I "$(dirname "$0")/05-copies.py" $S $W $W/tables/copies.tsv $(cd $W/runs; ls -d *.done | sed 's/\.done$//')
log "done: $W/tables/copies.tsv"
