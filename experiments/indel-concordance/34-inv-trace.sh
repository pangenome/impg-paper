#!/usr/bin/env bash
# Where does impg graph lose the inversions? Build the yeast12nd chrV graph (impg graph --deterministic, defaults as fg_default in
# 24-filter-paths.sh, or other options) with binaries of 33-inv-build.sh: 0a9c9e7 (32933b8 + pass trace) and fa697d1 or 4eacc15
# (+ POA in node orientation).
# IMPG_SMOOTH_TRACE_DIR dumps the input and output GFA of both smoothing passes (pass1.in.gfa = sorted seqwish graph).
# Per graph step (invtrace.py): reverse path steps, and the 37 kb inversion CR85 381,720-417,149 vs S288C 397,453-432,920 (bp
# stepped reverse, shared bp, inverted bp, CR85-only bp). On the final GFA: paths spell input (gfa_check.py), bridges (bridges.py),
# impg gfa2vcf largest LV=0 site (sitewin.py), all 70 SyRI INV calls (invgraph.py), VCF records over the S288C interval from
# impg gfa2vcf and vg deconstruct -a. Usage: 34-inv-trace.sh SCRIPTDIR THREADS 'name|SHA7|options' ... (on octopus01).
# Output: $W/<name>/, and $W/invtrace.tsv over all runs so far.
set -euxo pipefail
export TZ=CET-1   # the laptop's zone (CET, UTC+1)
S=$(readlink -f "$1"); T=$2; shift 2
W=/tmp/impg-paper/invsteps; FA=/tmp/impg-paper/filter-paths/in/chrV.fa.gz; G=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin
REFP=S288C#0#chrV; INV="CR85#0#chrV 381720 417149 S288C#0#chrV 397453 432920"; WA=80768; WB=251170
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
cd "$W"
log "start 34-inv-trace.sh: host $(hostname), scripts $S ($(cat "$S/COMMIT")), threads $T, runs $*"
echo "0697a49b18a2063053b81a545f5c1651  $FA" | md5sum -c
for run in "$@"; do
  IFS='|' read -r n sha o <<< "$run"; read -r -a opt <<< "$o"; B=/moosefs/guarracino/tools/impg-invsteps-$sha; D=$W/$n; mkdir -p "$D"
  log "$n: $(cat $B/BUILD.txt)"
  if [ ! -s "$D/impg.gfa" ]; then
    rm -rf "$D/debug" "$D/trace"; mkdir -p "$D/debug" "$D/trace"; t0=$(date +%s)
    IMPG_SMOOTH_TRACE_DIR=$D/trace PATH=$B:$G:$PATH $B/impg graph --sequence-files "$FA" -g "$D/impg.gfa" --temp-dir "$D" \
      --debug-dir "$D/debug" --deterministic "${opt[@]}" -t "$T" > "$D/graph.log" 2>&1
    log "$n: graph in $(($(date +%s) - t0)) s, md5 $(md5sum < "$D/impg.gfa" | cut -c1-8)"
  fi
  echo "$sha ${opt[*]}" > "$D/options.txt"
  # alignments: CR85 vs S288C reverse-strand records overlapping the CR85 interval, raw, filtered and final (no final.paf with --paf-file)
  for p in raw filtered final; do
    [ -s "$D/debug/$p.paf" ] || continue
    awk -F'\t' -v p=$p '$5 == "-" && (($1 ~ /^CR85#/ && $6 ~ /^S288C#/ && $3 < 417149 && $4 > 381720) || ($6 ~ /^CR85#/ && $1 ~ /^S288C#/ && $8 < 417149 && $9 > 381720)) {n++; l += $4 - $3} END {printf "%s\t%d\t%d\n", p, n, l}' "$D/debug/$p.paf"
  done > "$D/paf.inv.tsv"
  log "$n: PAF reverse CR85-S288C records over CR85 381,720-417,149 (set, records, query bp): $(tr '\n' ' ' < "$D/paf.inv.tsv")"
  raw=""; [ -s "$D/trace/seqwish.raw.gfa" ] && raw=seqwish_raw=$D/trace/seqwish.raw.gfa
  python3 -I "$S/indel-concordance/invtrace.py" $INV $raw seqwish_sorted=$D/trace/pass1.in.gfa pass1_700=$D/trace/pass1.out.gfa \
    pass2_1100=$D/trace/pass2.out.gfa final_gfaffix_sort=$D/impg.gfa > "$D/invtrace.tsv"
  python3 -I "$S/yeast235/gfa_check.py" "$D/impg.gfa" "$FA" > "$D/gfa.check.tsv" 2> "$D/gfa.check.log"
  python3 -I "$S/indel-concordance/bridges.py" "$D/impg.gfa" $REFP 5000 1 1000000 > "$D/bridges.all.tsv" 2> "$D/bridges.all.log"
  python3 -I "$S/indel-concordance/bridges.py" "$D/impg.gfa" $REFP 5000 $WA $WB > "$D/bridges.win.tsv" 2> "$D/bridges.win.log"
  [ -s "$D/impg.vcf" ] || $B/impg gfa2vcf -g "$D/impg.gfa" -r $REFP -o "$D/impg.vcf" -t "$T" > "$D/gfa2vcf.log" 2>&1
  python3 -I "$S/indel-concordance/sitewin.py" $WA $WB "$D/impg.vcf" > "$D/sitewin.tsv"
  python3 -I "$S/indel-concordance/invgraph.py" "$D/impg.gfa" "$D/impg.vcf" "$S/indel-concordance/results/filter-paths/invtruth/truth.tsv" $n > "$D/invgraph.tsv" 2> "$D/invgraph.log"
  [ -s "$D/vg-all.vcf" ] || $G/vg deconstruct -P S288C -a -t "$T" "$D/impg.gfa" > "$D/vg-all.vcf" 2> "$D/vg-all.log"
  # VCF records over the S288C inversion interval: tool, POS, REF bp, ALT bp list, LV, AT has a reverse traversal (vg)
  for v in impg vg-all; do
    awk -F'\t' -v t=$v '$1 !~ /^#/ && $2 <= 432920 && $2 + length($4) - 1 >= 397454 {lv = "NA"; if (match($8, /LV=[0-9]+/)) lv = substr($8, RSTART + 3, RLENGTH - 3)
      n = split($5, a, ","); s = ""; for (i = 1; i <= n; i++) s = s (i > 1 ? "," : "") length(a[i]); inv = ($8 ~ /AT=[^;]*</) ? "yes" : "no"
      print t "\t" $2 "\t" length($4) "\t" s "\t" lv "\t" inv}' "$D/$v.vcf"
  done > "$D/vcf.inv.tsv"
  log "$n: VCF records over S288C 397,454-432,920: impg $(awk '$1 == "impg"' "$D/vcf.inv.tsv" | wc -l), vg -a $(awk '$1 == "vg-all"' "$D/vcf.inv.tsv" | wc -l), largest REF $(sort -k3,3nr "$D/vcf.inv.tsv" | head -1 | tr '\t' ' '), vg AT with reverse traversal $(awk '$6 == "yes"' "$D/vcf.inv.tsv" | wc -l)"
  log "$n: check $(tail -1 "$D/gfa.check.tsv" | cut -f2-), bridges $(cat "$D/bridges.all.log") / $(cat "$D/bridges.win.log"), invgraph $(cat "$D/invgraph.log")"
done
# one row per run and graph step
{ printf 'run\t'; head -1 base/invtrace.tsv; for D in */; do D=${D%/}; if [ -s $D/invtrace.tsv ]; then tail -n +2 $D/invtrace.tsv | sed "s/^/$D\t/"; fi; done; } > invtrace.tsv
column -t invtrace.tsv >&2
log "end 34-inv-trace.sh"
