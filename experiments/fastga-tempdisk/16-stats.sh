#!/usr/bin/env bash
# Per alternative: joins the PAFs of its pieces (each piece is filtered per haplotype pair, so the join equals one filter
# over all), then paf_stats.py (same-chromosome fraction, off-chromosome bp) and cover.py (S288C#0 bp covered by each
# non-cerevisiae haplotype). Alternatives: old and new (runs/), those in alts.tsv, and the yeast12 checks.
# Usage: 16-stats.sh   (on lambda01)
source "$(dirname "$0")/alt.sh"
X=$W/alts; mkdir -p "$X"
{ printf 'old\t%s\nnew\t%s\n' "$W/runs/old/aln/alignments.paf" "$W/runs/new/aln/alignments.paf"
  printf 'v-new\tv-new\nv-new-sweepga\tv-new-sweepga\nv-old11\tv-old11\nv-B\tv-b1\nv-B\tv-b2\nv-B\tv-b3\nv-B\tv-b4\n' | awk -v w="$W" '{print $1 "\t" w "/pieces/" $2 "/out.paf"}'
  tail -n +2 "$W/alts.tsv" | awk -v w="$W" '{print $1 "\t" w "/pieces/" $2 "/out.paf"}'; } > "$X/pafs.tsv"
for a in $(cut -f1 "$X/pafs.tsv" | awk '!s[$0]++'); do
  case $a in v-*) spf=$ROOT/input/yeast12.species.tsv fai=$ROOT/input/yeast12.fa.fai ;; *) spf=$W/input/sub48.species.tsv fai=$W/input/sub48.fa.fai ;; esac
  mapfile -t f < <(awk -F'\t' -v a="$a" '$1 == a {print $2}' "$X/pafs.tsv")
  rm -f "$X/$a.paf"
  if [ ${#f[@]} = 1 ]; then ln -s "$(readlink -f "${f[0]}")" "$X/$a.paf"; else cat "${f[@]}" > "$X/$a.paf"; fi
  log "alternative $a: ${#f[@]} PAFs, $(wc -l < "$X/$a.paf") records"
  python3 -I "$W/scripts/paf_stats.py" "$X/$a.paf" "$spf" "$fai" "$X/$a"
  python3 -I "$W/scripts/cover.py" "$X/$a.paf" "$spf" > "$X/$a.cover.tsv"
done
