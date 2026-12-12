#!/usr/bin/env bash
# Defect (b): impg query -o gfa --deterministic with the 7 panel haplotypes as an archive of agc 2.1 (archive format 2),
# as an archive of ragc create (format 3), and as FASTA. Writes exit code, wall s, peak RSS KiB, GFA md5, last stderr line.
# Usage: 03-agc21.sh IMPG OUTDIR   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
BIN=$1; O=$2; mkdir -p "$O" "$X/agc"; R='S288C#0#chrII:545000-555000'
log "agc: $("$AGC21" 2>&1 | head -1)"
[ -s "$X/agc/yeast12-cer.agc21.agc" ] || "$AGC21" create -o "$X/agc/yeast12-cer.agc21.agc" "$PFA"
log "start defect (b) with $("$BIN" --version) on $R; agc 2.1 archive $(stat -c %s "$X/agc/yeast12-cer.agc21.agc") bytes"
printf 'run\texit\twall_s\tmax_rss_kib\tgfa_md5\tlast_stderr_line\n' > "$O/b.tsv"
for v in "fasta:$PFA" "ragc_v3:$GG/agc/yeast12-cer.agc" "agc21_v2:$X/agc/yeast12-cer.agc21.agc"; do
  IFS=: read -r n f <<< "$v"; rc=0; g=$O/b.$n.gfa
  /usr/bin/time -f '%e\t%M' -o "$g.time" "$BIN" query -a "$PAF" -r "$R" -d 200000 --subset-sequence-list "$SUB" --sequence-files "$f" -o gfa --deterministic -O "$g" -t 1 > "$g.log" 2>&1 || rc=$?
  printf '%s\t%s\t%s\t%s\t%s\n' "$n" "$rc" "$(tail -1 "$g.time")" "$( [ "$rc" = 0 ] && md5sum < "$g" | cut -d' ' -f1 || echo NA)" "$(grep -v '^\s*$' "$g.log" | tail -1)" >> "$O/b.tsv"
done
column -t -s $'\t' "$O/b.tsv" >&2
log "end defect (b)"
