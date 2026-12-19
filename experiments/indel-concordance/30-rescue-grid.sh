#!/usr/bin/env bash
# Label the reverse-strand FastGA records against the SyRI truth set (invlabel.py), keep the sweepga inversion-rescued records only if
# dev <= D (local diagonal, pafclass.py) and qlen >= L, build the yeast12nd chrV graph of each distinct PAF through 24-filter-paths.sh,
# and test every SyRI call in every graph (invgraph.py).
# Usage: 30-rescue-grid.sh SCRIPTDIR THREADS   (on octopus01, after 28-rescue-local.sh and 29-inv-truth.sh)
# Output: $W/invtruth/label.{records,bins,grid}.tsv, $W/ablate/grid_d<D>_l<L>.paf, graphs $W/ab_grid_*/, $W/invtruth/grid.graphs.tsv,
# $W/invtruth/invgraph.tsv
set -euxo pipefail
export TZ=CET-1
S=$(readlink -f "$1"); T=$2
W=/tmp/impg-paper/filter-paths; C=$W/classes/fg.records.tsv; PAF=$W/fg_default/debug/filtered.paf; A=$W/ablate; O=$W/invtruth
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start 30-rescue-grid.sh: scripts $S ($(cat "$S/COMMIT")), classes $C, PAF $PAF ($(wc -l < "$PAF") records), truth $O/truth.tsv ($(($(wc -l < "$O/truth.tsv") - 1)) calls)"
python3 -I "$S/indel-concordance/invlabel.py" "$C" "$O/truth.tsv" "$O/label"
args=(); declare -A seen
printf 'D\tL\tpaf_records\tpaf_md5\tgraph\n' > "$O/grid.graphs.tsv"
for D in 1000 2000 5000 10000 inf; do
  for L in 0 200 500 1000 2000; do
    f=$A/grid_d${D}_l$L.paf
    # $8 qlen, $13 dev, $17 plane sweep kept, $18 final
    awk -F'\t' -v OFS='\t' -v d=$D -v m=$L 'NR == FNR {if (FNR > 1 && $18 == 1 && ($17 == 1 || ((d == "inf" || $13 <= d + 0) && $8 >= m))) k[$1 OFS $2 OFS $3 OFS $4 OFS $5 OFS $6 OFS $7]; next}
      ($1 OFS $3 OFS $4 OFS $6 OFS $8 OFS $9 OFS $5) in k' "$C" "$PAF" > "$f"
    md=$(md5sum < "$f" | cut -c1-8)
    if [ -z "${seen[$md]:-}" ]; then seen[$md]=ab_grid_d${D}_l$L; args+=("ab_grid_d${D}_l$L|--paf-file=$f --no-filter"); fi
    log "grid D $D L $L: $(wc -l < "$f") records, md5 $md, graph ${seen[$md]}"
    printf '%s\t%s\t%s\t%s\t%s\n' $D $L "$(wc -l < "$f")" $md "${seen[$md]}" >> "$O/grid.graphs.tsv"
  done
done
bash "$S/indel-concordance/24-filter-paths.sh" "$S" "$T" "${args[@]}"
# SyRI calls in the graphs of the grid and the earlier reference graphs
{ printf 'graph\tid\ttype\tseq_a\tstart_a\tend_a\tseq_b\tstart_b\tend_b\tshared_bp\tinverted_bp\tstate\tlv0_s288c\n'
  for g in fg_default ab_norescue ab_noinvoff wf_default $(tail -n +2 "$O/grid.graphs.tsv" | cut -f5 | sort -u); do
    v=$W/$g/impg.vcf; [ -s "$v" ] || { log "$g: no VCF (gfa2vcf rejected the GFA), empty lv0_s288c column"; v=/dev/null; }
    python3 -I "$S/indel-concordance/invgraph.py" "$W/$g/impg.gfa" $v "$O/truth.tsv" $g | tail -n +2
  done; } > "$O/invgraph.tsv"
log "end 30-rescue-grid.sh"
