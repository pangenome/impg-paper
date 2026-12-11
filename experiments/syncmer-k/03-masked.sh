#!/usr/bin/env bash
# Masked nodes per syncmer length: impg genotype cos (same defaults as genotype-infer) on every window that genotype-infer
# typed for pos.AIS.30 (columns 3-5 of its calls), summed #shared_nodes_masked. Masking depends on the panel and the
# candidates, not on the reads; the pack only lets cos run. Replaces the cos block of 01-run.sh, which used one row per partition.
# Usage: 03-masked.sh K IMPG_BINARY   (lambda01, after 01-run.sh K)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
K=$1; BIN=$2
W=$ROOT/ci-tmp/syncmer-k/k$K
O=$W/cos-calls
PANEL=$W/yeast12-cer.k$K.syng
rm -rf "$O"; mkdir -p "$O"
grep -v '^#' "$W/pos.AIS.30.calls.tsv" | awk -F'\t' '!seen[$3":"$4"-"$5]++ {print $3"\t"$4"\t"$5}' > "$O/windows.tsv"
log "start masked k=$K: genotype cos on $(wc -l < "$O/windows.tsv") windows typed by genotype-infer in $W/pos.AIS.30.calls.tsv"
xargs -P "$THREADS" -L 1 bash -c '"$0" genotype cos -a "$1" -p "$2" -r "$4:$5-$6" --ploidy 2 --top-n 1 -t 1 > "$3/$4_$5_$6.tsv" 2> "$3/$4_$5_$6.log"; echo "$4:$5-$6	$?" >> "$3/exit.tsv"' "$BIN" "$PANEL" "$W/pos.AIS.30.pack" "$O" < "$O/windows.tsv"
log "k=$K genotype cos exit codes (count code): $(cut -f2 "$O/exit.tsv" | sort | uniq -c | tr '\n' ' ')"
awk -F'\t' '$2 != 0 {print $1}' "$O/exit.tsv" | while read -r r; do log "k=$K genotype cos $r failed: $(tail -1 "$O/$(echo "$r" | sed 's/:/_/; s/-\([0-9]*\)$/_\1/').log")"; done
log "k=$K shared_nodes_masked summed over windows: $(cat "$O"/*.tsv | awk -F'\t' '$1 == "#shared_nodes_masked" {n++; s += $2} END {print s " in " n " windows"}')"
log "end masked k=$K"
