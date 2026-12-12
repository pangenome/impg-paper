#!/usr/bin/env bash
# Defect (a): impg query on the yeast12 TPA with --sequence-files holding only the 7 panel haplotypes (a subset of the
# alignment's sequences) and --subset-sequence-list of their contigs. Runs -o bed and -o gfa with the panel FASTA, and
# -o bed with the full FASTA as control, and -o bed --approximate with both FASTAs. Writes exit code, wall s, peak RSS KiB and the last stderr line per run.
# Usage: 02-tpa-subset.sh IMPG OUTDIR   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
BIN=$1; O=$2; mkdir -p "$O"; R='S288C#0#chrII:545000-555000'
log "start defect (a) with $("$BIN" --version) on $R"
printf 'run\texit\twall_s\tmax_rss_kib\tlast_stderr_line\n' > "$O/a.tsv"
for v in "panel_bed:$PFA:bed:" "panel_gfa:$PFA:gfa:" "full_bed:$FULLFA:bed:" "panel_bed_approx:$PFA:bed:--approximate" "full_bed_approx:$FULLFA:bed:--approximate"; do
  IFS=: read -r n f fmt flag <<< "$v"; rc=0
  /usr/bin/time -f '%e\t%M' -o "$O/a.$n.time" "$BIN" query -a "$TPA" -r "$R" -d 200000 --subset-sequence-list "$SUB" --sequence-files "$f" -o "$fmt" -O "$O/a.$n.out" -t 1 $flag > "$O/a.$n.log" 2>&1 || rc=$?
  printf '%s\t%s\t%s\t%s\n' "$n" "$rc" "$(tail -1 "$O/a.$n.time")" "$(grep -v '^\s*$' "$O/a.$n.log" | grep -v 'note: run with' | tail -1)" >> "$O/a.tsv"
done
column -t -s $'\t' "$O/a.tsv" >&2
log "end defect (a)"
