#!/usr/bin/env bash
# Defect (b), ragc side: ragc listset and getset on the agc 2.1 archive (format 2) and on the ragc archive (format 3) of the
# 7 panel haplotypes, sequences compared with the panel FASTA as name<TAB>uppercase sequence, md5 of the sorted table.
# Usage: 08-ragc-agc21.sh RAGC OUTDIR   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
RAGC=$1; O=$2; mkdir -p "$O"
tab() { awk '/^>/ {if (n) print n "\t" s; n = substr($1, 2); s = ""; next} {s = s toupper($0)} END {if (n) print n "\t" s}' | sort; }
log "start ragc check with $RAGC"
ref=$(tab < "$PFA" | md5sum | cut -d' ' -f1)
printf 'archive\tlistset_exit\tsamples\tgetset_exit\tcontigs\tmd5_equals_fasta\tlast_stderr_line\n' > "$O/b_ragc.tsv"
for v in "agc21_v2:$X/agc/yeast12-cer.agc21.agc" "ragc_v3:$GG/agc/yeast12-cer.agc"; do
  IFS=: read -r n a <<< "$v"; rc=0; rc2=NA; samples=NA; contigs=NA; same=NA
  "$RAGC" listset "$a" > "$O/$n.listset" 2> "$O/$n.log" || rc=$?
  if [ "$rc" = 0 ]; then
    samples=$(wc -l < "$O/$n.listset"); rc2=0
    : > "$O/$n.fa"   # one getset per sample: ragc getset with several samples writes only the first
    while read -r smp; do "$RAGC" getset "$a" "$smp" >> "$O/$n.fa" 2>> "$O/$n.log" || rc2=$?; done < "$O/$n.listset"
    contigs=$(grep -c '^>' "$O/$n.fa"); [ "$(tab < "$O/$n.fa" | md5sum | cut -d' ' -f1)" = "$ref" ] && same=yes || same=no
  fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$n" "$rc" "$samples" "$rc2" "$contigs" "$same" "$(grep -v '^\s*$' "$O/$n.log" | tail -1)" >> "$O/b_ragc.tsv"
done
column -t -s $'\t' "$O/b_ragc.tsv" >&2
log "end ragc check; panel FASTA: $(grep -c '^>' "$PFA") contigs"
