#!/usr/bin/env bash
# What lies in the region-axis gaps that SYNG chains bridge and the PAF splits (syng_chain_bridge in
# refine-<commit>/<set>.compare.tsv): each gap of S288C#0 is aligned to SGD R64 (minimap2 -x asm5) and the R64 features
# it overlaps are listed (LTR_retrotransposon = Ty element, long_terminal_repeat = solo LTR).
# Usage: 14-gap-ty.sh REFINE_DIR MINIMAP2   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
R=$1; MM2=$2; O=$R/gaps; mkdir -p "$O"
zcat "$SGD_GFF" | awk '/^##FASTA/{f=1; next} f' > "$O/R64.fa"
zcat "$SGD_GFF" | awk -F'\t' -v OFS='\t' '!/^#/ && NF == 9 && ($3 == "LTR_retrotransposon" || $3 == "long_terminal_repeat" || $3 == "gene") {match($9, /Name=[^;]*/); print $1, $4 - 1, $5, $3 ":" substr($9, RSTART + 5, RLENGTH - 5)}' > "$O/R64.features.bed"
grep -ho "syng_chain_bridge ([^)]*([^)]*)[^)]*)" "$R"/*.compare.tsv | grep -o "region axis [0-9]* bp (S288C#0#[^)]*)" | grep -o "S288C#0#[^)]*" | sort -u \
  | awk -F'[:-]' '$3 - $2 >= 1000 {print $1 ":" $2 + 1 "-" $3}' > "$O/gaps.txt"
log "$(wc -l < "$O/gaps.txt") region-axis gaps of at least 1 kb"
"$TOOLS/samtools" faidx "$PFA" -r "$O/gaps.txt" > "$O/gaps.fa"
"$MM2" -x asm5 -c "$O/R64.fa" "$O/gaps.fa" 2> "$O/minimap2.log" | sort -k1,1 -k10,10nr | awk '!s[$1]++' > "$O/gaps.paf"
python3 -I - "$O/gaps.paf" "$O/R64.features.bed" "$O/gaps.txt" <<'PY'
import sys
paf = {f[0]: f for f in (l.split('\t') for l in open(sys.argv[1]))}
feat = [l.rstrip('\n').split('\t') for l in open(sys.argv[2])]
print('gap\tlength\tR64_hit\tidentity\tR64_features')
for g in (l.strip() for l in open(sys.argv[3])):
    c, se = g.rsplit(':', 1); s, e = map(int, se.split('-')); L = e - s + 1
    if g not in paf: print(f'{g}\t{L}\tnone\tNA\tNA'); continue
    f = paf[g]; ch, a, b = f[5], int(f[7]), int(f[8])
    ov = [x[3] for x in feat if x[0] == ch and int(x[1]) < b and int(x[2]) > a and not x[3].startswith('gene:')]
    print(f'{g}\t{L}\t{ch}:{a}-{b} (query {f[2]}-{f[3]})\t{int(f[9]) / int(f[10]):.4f}\t{",".join(ov) or "no Ty or LTR"}')
PY
