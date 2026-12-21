#!/usr/bin/env bash
# Candidate hub fixes on impg 9d150ec: `impg graph --deterministic` with one option per variant, one variant after the other
# on one host; per variant: wall time and peak memory, path check (every path spells its contig), hub count, impg gfa2vcf
# (records, LV=0 records, longest LV=0 REF), then
#   MODE=fig3d: the Fig. 3d strict comparison against PGGB -p 75 (strict-compare.sh, vcfbub -l 0 -a 10000 on both VCFs,
#               vcfwave b6f022c -t 24), as fig3-impg-main/strict-vcfbub.sh; PGGB files in <outdir>/../in/
#   MODE=wave:  vcfbub -l 0 -a 10000 and vcfwave b6f022c -t 24 on the impg VCF only (the strict step's cost), under
#               ulimit -v CAP_GB and a LIMIT_MIN time limit; output only counted.
# Rerun with the same arguments to rebuild the tables only: a variant with <outdir>/<variant>/done is not run again.
# Usage: B=<build dir> X=<experiments copy> [VARIANTS='name|opts;...'] [CAP_GB=200 LIMIT_MIN=180] 12-fixes.sh <set> <fasta> <threads> <outdir> <mode>
set -euxo pipefail
export TZ=CET-1   # the laptop's zone; octopus lacks the tzdata zone files
S=$(dirname "$(readlink -f "$0")"); N=$1; FA=$2; T=$3; O=$4; MODE=$5; REF='S288C#0#chrV'
IMPG=$B/target/release/impg; TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
export PATH=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH TMPDIR=$O/tmp
VCFBUB=/moosefs/guarracino/git/vcfbub/target/release/vcfbub; VW=/moosefs/guarracino/tools/vcflib-b6f022c/vcfwave
P=chrV.fa.gz.d43b9fa.11fba48.719d4a5.smooth.final
VARIANTS=${VARIANTS:-'control|;repeat-max-1|--repeat-max 1;min-repeat-dist-10k|--min-repeat-dist 10000;min-map-length-5k|--min-map-length 5000;min-match-len-101|--min-match-len 101'}
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$O/tmp"; rm -f "$O/done"
log "start 12-fixes $N: host $(hostname), $FA (md5 $(md5sum < "$FA" | cut -c1-12)), $("$IMPG" --version) (md5 $(md5sum < "$IMPG" | cut -c1-12)), threads $T, mode $MODE, variants '$VARIANTS'"
# records, LV=0 records, longest LV=0 REF and its POS of a variant's VCF
lv0() { grep -v '^#' "$1/impg.vcf" | awk -F'\t' '{n++} $8 ~ /(^|;)LV=0(;|$)/ {z++; l = length($4); if (l > m) {m = l; p = $2}} END {printf "%d\t%d\t%d\t%d", n, z, m, p}'; }
# fig3d: impg vcfwave seconds (sum of calls) and max RSS kB; wave: vcfbub records, vcfwave status, s, peak kB, records out
wave() {
  if [ "$MODE" = fig3d ]; then awk -F'\t' '$4 ~ /(^|\/)impg[^\/]*$/ {s += $1; if ($2 > m) m = $2} END {printf "%.1f\t%d", s, m}' "$1/vcfwave.tsv"; return; fi
  local ws wm wc st; read -r ws wm wc < <(tail -1 "$1/vcfwave.time")
  st=done; [ "$wc" = 124 ] && st=timeout; grep -q bad_alloc "$1/vcfwave.log" && st=memory_cap
  [ $st != done ] || [ "$wc" = 0 ] || { log "vcfwave exit $wc, see $1/vcfwave.log"; return 1; }
  printf '%s\t%s\t%s\t%s\t%s' "$(grep -vc '^#' "$1/vcfbub.vcf")" "$st" "$ws" "$wm" "$(cat "$1/vcfwave.count")"
}
IFS=';' read -r -a VS <<< "$VARIANTS"
for v in "${VS[@]}"; do
  name=${v%%|*}; opts=${v#*|}; D=$O/$name
  [ ! -e "$D/done" ] || { log "$name done before (done-file), kept"; continue; }
  rm -rf "$D"; mkdir -p "$D"; log "variant $name: options '$opts'"
  $TIME -f '%e\t%M' -o "$D/graph.time" "$IMPG" graph --sequence-files "$FA" -g "$D/impg.gfa" --temp-dir "$D" --deterministic -t "$T" $opts > "$D/graph.log" 2>&1
  python3 -I "$X/yeast235/gfa_check.py" "$D/impg.gfa" "$FA" > "$D/gfa.check.tsv" 2> "$D/gfa.check.log"
  python3 -I "$S/hubcount.py" "$D/impg.gfa" "$REF" "$N:$name" > "$D/hubs.row" 2> "$D/hubs.log"
  $TIME -f '%e\t%M' -o "$D/vcf.time" "$IMPG" gfa2vcf -g "$D/impg.gfa" -r "$REF" -o "$D/impg.vcf" -t "$T" > "$D/gfa2vcf.log" 2>&1
  log "variant $name: graph $(tr '\t' ' ' < "$D/graph.time") (s, peak kB), md5 $(md5sum < "$D/impg.gfa" | cut -c1-12); check $(tail -1 "$D/gfa.check.tsv" | cut -f5-10 | tr '\t' ' '); $(cat "$D/hubs.row"); gfa2vcf $(tr '\t' ' ' < "$D/vcf.time"); records, LV=0, longest LV=0, its POS: $(lv0 "$D")"
  if [ "$MODE" = fig3d ]; then
    # as fig3-impg-main/strict-vcfbub.sh
    VW_LOG=$D/vcfwave.tsv VW_REAL=$VW VCFWAVE=/moosefs/guarracino/tmp/impg-paper/gfa2vcf-nested/vcfwave-timed.sh VCFWAVE_OPTS='-p 0,19,39,3,39,3' \
      STRICT_POP=vcfbub VCFBUB=$VCFBUB VCFBUB_OPTS='-l 0 -a 10000' T=24 \
      bash "$X/indel-concordance/strict-compare.sh" "$D/impg.vcf" "$D/impg.gfa" "$O/../in/$P.S288C.vcf" "$O/../in/$P.gfa" "$FA" "$REF" "$D/strict" > "$D/strict.log" 2>&1
    log "variant $name: strict.tsv $(tr '\n' ';' < "$D/strict/strict.tsv"); impg vcfwave s, max RSS kB: $(wave "$D")"
  else
    "$VCFBUB" -l 0 -a 10000 -i "$D/impg.vcf" > "$D/vcfbub.vcf"
    ( ulimit -v $((${CAP_GB:-200} * 1024 * 1024)); exec $TIME -f '%e\t%M\t%x' -o "$D/vcfwave.time" timeout "${LIMIT_MIN:-180}m" "$VW" -t 24 --quiet -p 0,19,39,3,39,3 "$D/vcfbub.vcf" ) 2> "$D/vcfwave.log" \
      | awk '!/^#/ {n++} END {print n + 0}' > "$D/vcfwave.count" || log "variant $name: vcfwave pipeline exit $?, classified below"
    log "variant $name: vcfbub records, vcfwave status, s, peak kB, records out: $(wave "$D")"
  fi
  touch "$D/done"
done
{ if [ "$MODE" = fig3d ]; then w='wave_s\twave_peak_kb'; else w='vcfbub_records\twave_status\twave_s\twave_peak_kb\twave_records'; fi
  printf "variant\toptions\tgraph_s\tgraph_peak_kb\tgfa_md5\tpaths_equal/differ/bp_without_path\t$(python3 -I "$S/hubcount.py" --header | cut -f2-)\tgfa2vcf_s\tgfa2vcf_peak_kb\trecords\tlv0_records\tlv0_longest\tlv0_longest_pos\t$w\n"
  for v in "${VS[@]}"; do D=$O/${v%%|*}
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${v%%|*}" "${v#*|}" "$(paste -s "$D/graph.time")" "$(md5sum < "$D/impg.gfa" | cut -c1-12)" \
      "$(tail -1 "$D/gfa.check.tsv" | cut -f8-10 | tr '\t' '/')" "$(cut -f2- "$D/hubs.row")" "$(paste -s "$D/vcf.time")" "$(lv0 "$D")" "$(wave "$D")"
  done; } > "$O/fixes.tsv"
if [ "$MODE" = fig3d ]; then for v in "${VS[@]}"; do sed "s/^/${v%%|*}\t/" "$O/${v%%|*}/strict/strict.tsv"; done > "$O/strict.all.tsv"; fi
# Fig. 3d numbers per variant: strict SNV and indel counts (impg, PGGB, shared), impg vs minimap2 (ti) indel precision, all recall
if [ "$MODE" = fig3d ]; then awk -F'\t' 'BEGIN {print "variant\tsnv_impg\tsnv_pggb\tsnv_shared\tindel_impg\tindel_pggb\tindel_shared\tti_indel_precision\tti_all_precision\tti_all_recall"}
  $2 == "strict" && $3 == "snv" {s[$1] = $4 "\t" $5 "\t" $6} $2 == "strict" && $3 == "indel" {i[$1] = $4 "\t" $5 "\t" $6}
  $2 == "ti" && $3 == "indel" {p[$1] = $8} $2 == "ti" && $3 == "all" {a[$1] = $8 "\t" $9; if (!($1 in o)) {o[$1] = ++n; v[n] = $1}}
  END {for (k = 1; k <= n; k++) print v[k] "\t" s[v[k]] "\t" i[v[k]] "\t" p[v[k]] "\t" a[v[k]]}' "$O/strict.all.tsv" > "$O/fig3d.tsv"; fi
column -t -s$'\t' "$O/fixes.tsv" >&2
log "end 12-fixes $N"; touch "$O/done"
