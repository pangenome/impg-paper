#!/usr/bin/env bash
# Is `impg graph --deterministic` with one seqwish option reproducible? Builds the graph REPS times on one host and prints
# per run: md5, hub count (hubcount.py), gfa2vcf records, LV=0 records, longest LV=0 REF and its POS.
# Usage: B=<build dir> 13-rerun.sh <set> <fasta> <threads> <outdir> <reps> [graph options]   (octopus); rows in <outdir>/rerun.tsv
set -euxo pipefail
export TZ=CET-1
S=$(dirname "$(readlink -f "$0")"); N=$1; FA=$(readlink -f "$2"); T=$3; O=$(readlink -m "$4"); R=$5; shift 5; REF='S288C#0#chrV'
IMPG=$B/target/release/impg; export PATH=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$O"; log "start 13-rerun $N: host $(hostname), load $(cut -d' ' -f1-3 /proc/loadavg), $FA, threads $T, $R runs, options '$*'"
for i in $(seq 1 "$R"); do
  D=$O/run$i; rm -rf "$D"; mkdir -p "$D"
  "$IMPG" graph --sequence-files "$FA" -g "$D/impg.gfa" --temp-dir "$D" --deterministic -t "$T" "$@" > "$D/graph.log" 2>&1
  "$IMPG" gfa2vcf -g "$D/impg.gfa" -r "$REF" -o "$D/impg.vcf" -t "$T" > "$D/gfa2vcf.log" 2>&1
  lv0=$(grep -v '^#' "$D/impg.vcf" | awk -F'\t' '{n++} $8 ~ /(^|;)LV=0(;|$)/ {z++; l = length($4); if (l > m) {m = l; p = $2}} END {printf "%d\t%d\t%d\t%d", n, z, m, p}')
  printf '%s\t%s\t%s\t%s\t%s\n' "run$i" "$*" "$(md5sum < "$D/impg.gfa" | cut -c1-12)" "$(python3 -I "$S/hubcount.py" "$D/impg.gfa" "$REF" "$N:run$i" 2> /dev/null | cut -f2-)" "$lv0" | tee -a "$O/rerun.tsv"
  rm -f "$D/impg.gfa"   # keep the VCF and logs only
done
log "end 13-rerun $N: $(cut -f3 "$O/rerun.tsv" | sort -u | wc -l) distinct md5 in $(wc -l < "$O/rerun.tsv") runs"
