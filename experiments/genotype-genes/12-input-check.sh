#!/usr/bin/env bash
# Graph inputs of the third path: impg query -o gfa --deterministic on the first 5 regions of each set (BED order), with
# the FastGA alignment as PAF or TPA and the sequences as FASTA or AGC (ragc create of the panel FASTA; impg reads AGC
# through ragc ebfa5eb, which cannot open the archives of agc 2.1 on lambda01). Prints the GFA md5 of the four inputs.
# TPA needs --sequence-files for every contig of the alignment (yeast12.fa), not only the panel (see README).
# Usage: 12-input-check.sh IMPG CORES
set -euxo pipefail
source "$(dirname "$0")/config.sh"
BIN=$1; O=$W/input-check; mkdir -p "$O"
TPA=$ROOT/align/yeast12/fastga/none/tpa/aln/alignments.tpa
[ -s "$W/agc/yeast12-cer.agc" ] || "$W/ragc/bin/ragc" create -t 4 -o "$W/agc/yeast12-cer.agc" "$PFA"
[ -s "$W/agc/yeast12.agc" ] || "$W/ragc/bin/ragc" create -t 4 -o "$W/agc/yeast12.agc" "$ROOT/input/yeast12.fa"
printf 'region\tinput\texit\twall_s\tmax_rss_kib\tmd5\n' > "$O/check.tsv"
for set in complex all; do
  head -5 "$W/regions/$set.refined.bed" | while IFS=$'\t' read -r c s e lab; do
    for v in "paf_fasta:$FASTGA_PAF:$PFA" "paf_agc:$FASTGA_PAF:$W/agc/yeast12-cer.agc" "tpa_fasta:$TPA:$ROOT/input/yeast12.fa" "tpa_agc:$TPA:$W/agc/yeast12.agc"; do
      IFS=: read -r n a f <<< "$v"; g=$O/${c}_${s}_${e}.$n.gfa; rc=0
      /usr/bin/time -f '%e\t%M' -o "$g.time" taskset -c "$2" "$BIN" query -a "$a" -r "S288C#0#$c:$s-$e" -d 200000 --subset-sequence-list "$W/regions/panel.contigs.txt" --sequence-files "$f" -o gfa --deterministic -O "$g" -t 1 > "$g.log" 2>&1 || rc=$?
      printf '%s\t%s\t%s\t%s\t%s\n' "${c}_${s}_${e}" "$n" "$rc" "$(tail -1 "$g.time")" "$( [ "$rc" = 0 ] && md5sum < "$g" | cut -d' ' -f1 || echo NA)" >> "$O/check.tsv"
    done
  done
done
column -t "$O/check.tsv" >&2
log "regions with one md5 over the four inputs: $(awk -F'\t' 'NR > 1 {m[$1][$6] = 1} END {n = 0; for (r in m) if (length(m[r]) == 1) n++; print n}' "$O/check.tsv") of $(tail -n +2 "$O/check.tsv" | cut -f1 | sort -u | wc -l)"
