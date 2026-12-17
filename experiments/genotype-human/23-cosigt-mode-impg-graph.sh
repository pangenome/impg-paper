#!/usr/bin/env bash
# impg genotype cos (COSIGT default of PR #443) on impg's own region graphs (rerun 4c9ab4f1, $F/graph/REGION/g.gfa and its bwa-mem2 index),
# with COSIGT's recruited reads aligned as in 16-graph-pair.sh (bwa-mem2 mem -p -h 10000 -c 500, gfainject --alt-hits
# 10000) and impg project (length-normalized, --weight-queries). Isolates the graph: the same genotyper as COSIGT
# (21-cosigt-mode.sh shows equal calls on COSIGT's graph), impg's graph instead of COSIGT's PGGB graph.
# Writes $O/REGION.calls.tsv (region, sample, impg_graph_cosigt, haplotype 1, haplotype 2, cosine) and $O/REGION.mask.tsv.
# GFA=dir with REGION/g.gfa replaces the graph (same paths, so the same bwa-mem2 index); OUT=dir replaces the output dir.
# Usage: IMPG_COSIGT_BIN=... [GFA=dir] [OUT=dir] 23-cosigt-mode-impg-graph.sh REGION
set -euxo pipefail
source "$(dirname "$0")/config.sh"
F=/moosefs/guarracino/impg-paper/genotype-human-full   # rerun 4c9ab4f1 work directory (region graphs)
r=$1; C=${r%%_*}; R=$W/cosigt-run/results; G=$F/graph/$r; O=${OUT:-$W/cosigt-mode/impg-graph}; GF=${GFA:-$F/graph}/$r/g.gfa; B=$IMPG_COSIGT_BIN
BWA=$CS/4d9857c95df2fc38b7fb5cb19dfa44be.simg; GFI=$CS/1655442057f25b4c19bee3ecfa4e4b76.simg
mkdir -p "$O"; [ -s "$G/prep.done" ] || { log "$r: no impg graph or index in $G"; exit 1; }
X=/dev/shm/guarracino-cosigt-mode-ig/$r; rm -rf "$X"; mkdir -p "$X"; trap 'rm -rf "$X"' EXIT
log "start $r: impg $B, graph $G/g.gfa ($(grep -c '^S' "$GF") nodes, $(grep -c '^P' "$GF") paths)"
: > "$O/$r.calls.tsv"; first=1
for s in $PILOT; do
  m=$R/samtools/fasta/$s/$C/$r/$r.mapped.fasta.gz; u=$R/kfilt/$s/$C/$r/$r.unmapped.fasta.gz
  zcat "$m" "$u" | apptainer exec -B "$W" -B "$F" "$BWA" bwa-mem2 mem -t 1 -p -h 10000 -c 500 "$G/paths.fa" /dev/stdin 2> "$X/$s.bwa.log" \
    | apptainer exec -B "$W" -B "$F" "$GFI" gfainject --gfa "$GF" --sam - --alt-hits 10000 > "$X/$s.gaf" 2> "$X/$s.gfainject.log"
  if [ -s "$X/$s.gaf" ]; then
    "$B" project --gfa "$GF" --gaf "$X/$s.gaf" --graph-contribution-model length-normalized --weight-queries \
      -o pack-tsv -O "$X/$s.pack.tsv" -t 1 > "$O/$r.$s.project.log" 2>&1
  else
    log "$r $s: empty GAF, impg pack with no coverage"
    printf '#feature_space\tgfa-segment\n#graph_contribution_model\tlength-normalized\n' > "$X/$s.pack.tsv"
  fi
  "$B" genotype cos --graph "$GF" -p "$X/$s.pack.tsv" --ploidy 2 --top-n 1 \
    --graph-contribution-model length-normalized -t 1 > "$O/$r.$s.cos.tsv" 2> "$O/$r.$s.cos.log"
  awk -F'\t' -v r="$r" -v s="$s" '!/^#/ {split($9, h, ","); print r "\t" s "\timpg_graph_cosigt\t" h[1] "\t" h[2] "\t" $4; exit}' \
    "$O/$r.$s.cos.tsv" >> "$O/$r.calls.tsv"
  if [ $first = 1 ]; then
    grep -h 'node mask cosigt' "$O/$r.$s.cos.log" | sed -E 's/.*: ([0-9]+) of ([0-9]+) nodes masked: low complexity ([0-9]+) .*\] ([0-9]+)$/\3\t\4\t\1\t\2/' \
      | awk -v r="$r" '{print r "\timpg_graph\t" $0}' > "$O/$r.mask.tsv"
    first=0
  fi
done
log "end $r: $(wc -l < "$O/$r.calls.tsv") call rows"
echo 0 > "$O/$r.done"
