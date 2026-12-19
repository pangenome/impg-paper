#!/usr/bin/env bash
# FastGA and wfmash take different sweepga filters in impg 32933b8 (--num-mappings auto: 1:1 with FastGA, many:many with wfmash).
# Build the yeast12nd chrV graph (impg graph --deterministic, as fig3-impg-main/run.sh) with each aligner under each filter setting,
# keep the raw and filtered PAF (--debug-dir), and measure per setting: PAF records kept, graph nodes and bp, path check
# (gfa_check.py), bridge nodes (bridges.py, steps > 5 kb apart on S288C, whole chrV and the 80,768-251,170 window), impg gfa2vcf
# (largest LV=0 site, SNV/indel/other ALT alleles).
# Usage: 24-filter-paths.sh SCRIPTDIR THREADS 'name|options' ...   (on octopus01, the only host where the bundled wfmash runs;
# SCRIPTDIR a copy of experiments/ with a COMMIT file). Output: $W/<name>/ and $W/filter-paths.tsv (all settings run so far)
set -euxo pipefail
export TZ=CET-1   # the laptop's zone (CET, UTC+1)
S=$(readlink -f "$1"); T=$2; shift 2
IMPGDIR=/moosefs/guarracino/tools/impg-main-32933b8
export PATH=$IMPGDIR:/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH
W=/tmp/impg-paper/filter-paths; FA=$W/in/chrV.fa.gz
REFP=S288C#0#chrV; WA=80768; WB=251170
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$W"; cd "$W"
log "start 24-filter-paths.sh: host $(hostname), $(impg --version), $(cat $IMPGDIR/BUILD.txt), scripts $S ($(cat "$S/COMMIT")), threads $T, settings $*"
echo "0697a49b18a2063053b81a545f5c1651  $FA" | md5sum -c
for st in "$@"; do
  n=${st%%|*}; read -r -a opt <<< "${st#*|}"; D=$W/$n; mkdir -p "$D"
  echo "${st#*|}" > "$D/options.txt"
  if [ ! -s "$D/impg.gfa" ]; then
    rm -rf "$D/debug"; mkdir -p "$D/debug"; t0=$(date +%s)
    impg graph --sequence-files "$FA" -g "$D/impg.gfa" --temp-dir "$D" --debug-dir "$D/debug" --deterministic "${opt[@]}" -t "$T" > "$D/graph.log" 2>&1
    log "$n: graph in $(($(date +%s) - t0)) s"
  fi
  grep -q "^P	$REFP	" "$D/impg.gfa" || { log "$n: no $REFP path"; exit 1; }
  log "$n (${opt[*]:-no option}): $(grep -o 'kept [0-9]* of [0-9]* alignments.*' "$D/graph.log" || echo 'no filter line'), raw $(wc -l < "$D/debug/raw.paf"), filtered $(wc -l < "$D/debug/filtered.paf"), GFA md5 $(md5sum < "$D/impg.gfa" | cut -c1-8), $(awk '$1 == "S" {n++; l += length($3)} END {print n " nodes, " l " bp"}' "$D/impg.gfa")"
  # impg gfa2vcf rejects a GFA whose path steps twice on a node without the self-loop link (seen with the seqwish engine and with
  # --scaffold-filter 1:1): those settings get NA in the VCF columns, any other gfa2vcf error stops the run
  vcf=1
  if [ ! -s "$D/impg.vcf" ] && ! impg gfa2vcf -g "$D/impg.gfa" -r $REFP -o "$D/impg.vcf" -t "$T" > "$D/gfa2vcf.log" 2>&1; then
    grep -q 'has no 0M link between' "$D/gfa2vcf.log" || { log "$n: gfa2vcf failed: $(tail -1 "$D/gfa2vcf.log")"; exit 1; }
    vcf=0; rm -f "$D/impg.vcf"; log "$n: no VCF, gfa2vcf: $(grep -o 'path .* has no 0M link between .*' "$D/gfa2vcf.log")"
  fi
  python3 -I "$S/yeast235/gfa_check.py" "$D/impg.gfa" "$FA" > "$D/gfa.check.tsv" 2> "$D/gfa.check.log"
  python3 -I "$S/indel-concordance/bridges.py" "$D/impg.gfa" $REFP 5000 1 1000000 > "$D/bridges.all.tsv" 2> "$D/bridges.all.log"
  python3 -I "$S/indel-concordance/bridges.py" "$D/impg.gfa" $REFP 5000 $WA $WB > "$D/bridges.win.tsv" 2> "$D/bridges.win.log"
  if [ $vcf = 1 ]; then
    python3 -I "$S/indel-concordance/sitewin.py" $WA $WB "$D/impg.vcf" > "$D/sitewin.tsv"
    python3 -I "$S/indel-concordance/vcftypes.py" "$D/impg.vcf" > "$D/vcftypes.tsv"
  else
    printf 'impg.vcf\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n' > "$D/sitewin.tsv"; printf 'impg.vcf\tNA\tNA\tNA\tNA\tNA\tNA\n' > "$D/vcftypes.tsv"
  fi
  log "$n: bridges $(cat "$D/bridges.all.log"), $(cat "$D/bridges.win.log"); check $(tail -1 "$D/gfa.check.tsv" | cut -f2-)"
done
# one row per setting: PAF, graph, check, bridges, largest LV=0 site, ALT allele types over all levels
{ printf 'setting\toptions\tpaf_raw\tpaf_kept\tnodes\tnode_bp\tpaths_equal\tpaths_differ\tbridges_chrV\tbridges_window\tbridge_max_span\trecords\tlv0\tlv0_max_ref\tlv0_max_pos\twindow_lv0\tsnv\tindel\tother\n'
  for D in "$W"/*/; do
    D=${D%/}; [ -s "$D/vcftypes.tsv" ] || continue
    printf '%s\t%s\t%s\t%s\t' "$(basename "$D")" "$(cat "$D/options.txt")" "$(wc -l < "$D/debug/raw.paf")" "$(wc -l < "$D/debug/filtered.paf")"
    tail -1 "$D/gfa.check.tsv" | awk -F'\t' '{printf "%s\t%s\t%s\t%s\t", $2, $3, $8, $9}'
    printf '%s\t%s\t%s\t' "$(awk '{print $1}' "$D/bridges.all.log")" "$(awk '{print $1}' "$D/bridges.win.log")" "$(awk -F'\t' 'NR > 1 && $6 > m {m = $6} END {print m + 0}' "$D/bridges.all.tsv")"
    awk -F'\t' '$1 ~ /impg.vcf$/ {printf "%s\t%s\t%s\t%s\t%s\t", $2, $3, $4, $5, $9}' "$D/sitewin.tsv"
    awk -F'\t' '$1 ~ /impg.vcf$/ {printf "%s\t%s\t%s\n", $5, $6, $7}' "$D/vcftypes.tsv"
  done; } > filter-paths.tsv
cat filter-paths.tsv >&2
log "end 24-filter-paths.sh"
