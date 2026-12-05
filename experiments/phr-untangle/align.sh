#!/usr/bin/env bash
# All-vs-all alignment of the synthetic flanks as in the 2026 PHR pipeline:
# one wfmash run per target sequence (--target-prefix), -p 95, default -n 1.
# Segment length 1 kb and block length 5 kb so that the 15-20 kb planted blocks map.
# usage: align.sh FASTA OUTDIR THREADS
set -euxo pipefail
fa=$1; out=$2; threads=$3
mkdir -p "$out/paf"
echo "align.sh start $(date '+%F %T %Z'): wfmash $(wfmash --version 2>&1 | head -1), fasta $fa"
cut -f 1 "$fa.fai" > "$out/sequences.txt"
# a --target-prefix must not be the prefix of another name
while read -r s; do
  n=$(grep -c "^$s" "$out/sequences.txt")
  [ "$n" -eq 1 ] || { echo "ERROR: $s is a prefix of $n names"; exit 1; }
done < "$out/sequences.txt"
: > "$out/paf.list"
while read -r s; do
  f="$out/paf/all-vs-$(echo "$s" | tr ':@#-' '____').paf"
  wfmash -p 95 -s 1000 -l 5000 --target-prefix "$s" -t "$threads" "$fa" > "$f" 2>> "$out/wfmash.stderr"
  echo "$f" >> "$out/paf.list"
done < "$out/sequences.txt"
echo "align.sh end $(date '+%F %T %Z'): $(wc -l < "$out/paf.list") PAF files, $(cat $(cat "$out/paf.list") | wc -l) records"
