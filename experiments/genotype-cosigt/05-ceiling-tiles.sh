#!/usr/bin/env bash
# Ceiling of the yeast12 genotype score for BBF: identities of BBF#1/BBF#2 to every panel haplotype in each scored window
# (genotype_score.py identity.tsv of 08-genotype.sh) and in 10 kb tiles of the S288C#0 windows, computed with
# genotype_score.py on a placeholder mosaic of the tiles (only its identity.tsv is used), then summarised by ceiling.py.
# Usage: 05-ceiling-tiles.sh   (lambda01, cores 0-31)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-check
S=$W/scripts
Y=$ROOT/analysis/yeast12/genotype
O=$W/ceiling
mkdir -p "$O"
grep -v '^#' "$Y/sim.30.mosaic.tsv" | cut -f2-5 | sort -u | awk -F'\t' -v OFS='\t' '$2 ~ /^S288C#0#/ {for (s = $3; s < $4; s += 10000) {e = (s + 10000 < $4) ? s + 10000 : $4; for (p = 0; p < 2; p++) print p, $1, $2, s, e, $2, s, e}}' > "$O/tiles.mosaic.tsv"
log "$(awk '$1 == 0' "$O/tiles.mosaic.tsv" | wc -l) tiles of 10 kb in the S288C#0 windows of sim.30"
python3 -I "$S/genotype_score.py" "$IMPG" "$Y/eval/aln/alignments.paf" "$Y/eval/eval.impg" "$Y/eval.fa" "$Y/panel.haplotypes.txt" "$O/score" "tiles=$O/tiles.mosaic.tsv=BBF#1,BBF#2" > "$O/score.log" 2>&1
for s in sim.2 sim.5 sim.10 sim.30; do python3 -I "$S/ceiling.py" "$Y/score/identity.tsv" "$Y/score/windows.tsv" "$s" BBF#1,BBF#2 "$O/score/identity.tsv"; done > "$O/ceiling.txt"
python3 -I "$S/ceiling.py" "$Y/score/identity.tsv" "$Y/score/windows.tsv" sra.AIS AIS#1,AIS#2 >> "$O/ceiling.txt"
cat "$O/ceiling.txt" >&2
log "end ceiling"
