#!/bin/bash
# Run impg query, refine, similarity and query -o gfa on each candidate region of S288C#0 ($FA, FastGA all pairs).
set -euxo pipefail
source "$(dirname "$0")/config.sh"
FLANK=5000
D=10k
COMMIT=$(impg_commit)
IDX=$W/$(basename $FA .fa).fastga.paf.${COMMIT:0:7}.impg
O=$W/screen
mkdir -p $O
printf 'impg_commit\t%s\nimpg_binary\t%s\nimpg_version\t%s\n' $COMMIT $IMPG "$($IMPG --version)" > $O/impg-version.tsv
log "start screen: flank $FLANK bp, merge distance $D, alignments $PAF, impg $COMMIT ($IMPG)"

# Candidate regions: span of the S288C#0 gene placements of each cluster, plus FLANK bp per side (clipped to the contig).
awk -F'\t' -v F=$FLANK 'BEGIN {
    split("CUP1:CUP1-1,CUP1-2 ENA:ENA1,ENA2,ENA5 ASP3:ASP3-1,ASP3-2,ASP3-3,ASP3-4 MAL1:MAL11,MAL12,MAL13 MAL3:MAL31,MAL32,MAL33 ARR:ARR1,ARR2,ARR3 FLO1:FLO1", c, " ")
    for (i in c) { split(c[i], p, ":"); n = split(p[2], g, ","); for (j = 1; j <= n; j++) cl[g[j]] = p[1] }
  }
  NR == FNR { len[$1] = $2; next }
  FNR > 1 && ($1 in cl) { k = cl[$1]; ctg[k] = $7
    if (!(k in s) || $8 < s[k]) s[k] = $8
    if (!(k in e) || $9 > e[k]) e[k] = $9 }
  END { for (k in s) { a = s[k] - F; b = e[k] + F; if (a < 0) a = 0; if (b > len[ctg[k]]) b = len[ctg[k]]
    print ctg[k] "\t" a "\t" b "\t" k "\t" s[k] "\t" e[k] } }' $FA.fai $W/genes.S288C.tsv | sort -k4,4 > $O/candidates.bed
cat $O/candidates.bed
[ "$(wc -l < $O/candidates.bed)" -eq 7 ]

while IFS=$'\t' read -r ctg a b name gs ge; do
  R="$ctg:$a-$b"
  log "== $name $R (genes $gs-$ge, $((b - a)) bp)"
  $TS $IMPG query -a $PAF -i $IDX -r "$R" -d 0 -o bed -t $T > $O/$name.d0.bed 2> $O/$name.d0.bed.log
  $TS $IMPG query -a $PAF -i $IDX -r "$R" -d 0 -o paf -t $T > $O/$name.d0.paf 2> $O/$name.d0.paf.log
  $TS $IMPG query -a $PAF -i $IDX -r "$R" -d $D -o bed -t $T > $O/$name.bed 2> $O/$name.bed.log
  $TS $IMPG query -a $PAF -i $IDX -r "$R" -d $D -x -o bed -t $T > $O/$name.x.bed 2> $O/$name.x.bed.log
  log "$name query: $(wc -l < $O/$name.d0.bed) intervals at -d 0, $(wc -l < $O/$name.bed) at -d $D, $(wc -l < $O/$name.x.bed) at -d $D -x"
  $TS $IMPG refine -a $PAF -i $IDX -r "$R" -d $D --pansn-mode haplotype -t $T --support-output $O/$name.refine.support.bed > $O/$name.refine.tsv 2> $O/$name.refine.log
  cat $O/$name.refine.tsv
  $TS $IMPG similarity -a $PAF -i $IDX -r "$R" -d $D --sequence-files $FA --gfa-engine poa --delim '#' --delim-pos 2 -t $T > $O/$name.similarity.tsv 2> $O/$name.similarity.log
  $TS $IMPG similarity -a $PAF -i $IDX -r "$R" -d $D --sequence-files $FA --gfa-engine poa --delim '#' --delim-pos 2 --pca -t $T > $O/$name.pca.tsv 2> $O/$name.pca.log
  cat $O/$name.pca.tsv
  $TS $IMPG query -a $PAF -i $IDX -r "$R" -d $D --sequence-files $FA -o gfa --deterministic --force-large-region -O $O/$name -t $T > $O/$name.gfa.log 2>&1
  awk '$1 == "S" {s++; bp += length($3)} $1 == "L" {l++} $1 == "P" {p++} END {print "graph S", s, "bp", bp, "L", l, "P", p}' $O/$name.gfa
  log "$name done"
done < $O/candidates.bed
log "end screen"
