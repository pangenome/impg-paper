#!/usr/bin/env bash
# Regions: the 326 COSIGT CMRG regions (stratum cmrg_sd if they overlap a UCSC hg38 genomicSuperDups segmental duplication by
# at least 1 bp, else cmrg_nonsd) plus 7 multi-copy regions (stratum multicopy): Ensembl GRCh38 gene bodies of AMY1A, NBPF10,
# SMN1, RHD, CYP2D6, LPA (rest.ensembl.org lookup/symbol, 2026-12-21) and one LPA KIV-2 unit (chr6:160617989-160623535, period
# 5,546 bp in a minimap2 -X self-alignment of LPA). Writes $W/regions/regions.tsv (name chrom start end stratum) and per
# chromosome BEDs in SYNG/PAF names (grch38#1#CHR).
set -euxo pipefail
source "$(dirname "$0")/config.sh"
cd $W/regions
[ -s genomicSuperDups.txt.gz ] || curl -fsS -o genomicSuperDups.txt.gz https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/genomicSuperDups.txt.gz
zcat genomicSuperDups.txt.gz | awk -v OFS='\t' '{print $2, $3, $4}' | sort -k1,1 -k2,2n > sd.bed
log "segmental duplications: $(wc -l < sd.bed) rows"
cat > genes.bed <<'G'
chr1	103650591	103664629	mc_AMY1A
chr1	146064710	146229000	mc_NBPF10
chr5	70925029	70953942	mc_SMN1
chr1	25272392	25330445	mc_RHD
chr22	42120961	42131727	mc_CYP2D6
chr6	160531481	160664276	mc_LPA
chr6	160617989	160623535	mc_LPA_KIV2
G
python3 -I - "$CMRG" <<'P' > regions.tsv
import sys
from collections import defaultdict
sd = defaultdict(list)
for l in open("sd.bed"):
    c, a, b = l.split()
    sd[c].append((int(a), int(b)))
print("name\tchrom\tstart\tend\tstratum")
n = defaultdict(int)
for path, mc in ((sys.argv[1], False), ("genes.bed", True)):
    for l in open(path):
        c, a, b, g = l.split()[:4]
        a, b = int(a), int(b)
        s = "multicopy" if mc else ("cmrg_sd" if any(x < b and y > a for x, y in sd[c]) else "cmrg_nonsd")
        n[s] += 1
        print(f"{c}_{a}_{b}_{g}\t{c}\t{a}\t{b}\t{s}")
print(dict(n), file=sys.stderr)
P
rm -f bed.*.bed
awk -F'\t' -v OFS='\t' 'NR > 1 {print "grch38#1#" $2, $3, $4, $1 > "bed." $2 ".bed"}' regions.tsv
log "regions: $(($(wc -l < regions.tsv) - 1)) in $(ls bed.*.bed | wc -l) chromosomes"
