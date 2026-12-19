#!/usr/bin/env bash
# Does dropping short alignments before graph construction remove the 170 kb LV=0 site (S288C chrV:80,768) of the impg 32933b8
# yeast12nd chrV graph? Same command as fig3-impg-main/run.sh (impg graph --deterministic on chrV.fa.gz), varying only the
# alignment filter: baseline, --min-map-length 500, 1k, 5k, and the seqwish repeat filter --repeat-max 1 (at most one base per
# sequence in a transitive closure). Per setting: graph nodes and bp, path check (gfa_check.py), bridge nodes (bridges.py, steps
# > 5 kb apart on S288C, whole chrV and the 80,768-251,170 window), impg gfa2vcf and vg deconstruct -a (largest LV=0 site,
# LV=0 records, SNV/indel/other ALT alleles). STRICT='setting ...' also runs strict-compare.sh against PGGB -p 75 for those settings.
# Usage: [STRICT=...] 21-minmap.sh SCRIPTDIR [THREADS]   (on octopus07; SCRIPTDIR a copy of experiments/ with a COMMIT file)
# Output: $W/<setting>/ and $W/minmap.tsv
set -euxo pipefail
export TZ=CET-1   # the laptop's zone (CET, UTC+1); octopus lacks the tzdata zone files
S=$(readlink -f "$1"); T=${2:-32}
IMPGDIR=/moosefs/guarracino/tools/impg-main-32933b8
G=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin
export PATH=$IMPGDIR:$G:$PATH VCFWAVE=/moosefs/guarracino/tools/vcflib-b6f022c/vcfwave VCFWAVE_OPTS='-p 0,19,39,3,39,3'
F=/scratch/guarracino/tmp/impg-paper/fig3-32933b8/in
P=chrV.fa.gz.d43b9fa.11fba48.719d4a5.smooth.final
W=/scratch/guarracino/tmp/impg-paper/minmap
REFP=S288C#0#chrV; WA=80768; WB=251170
SETTINGS=(base: mml500:--min-map-length=500 mml1k:--min-map-length=1k mml5k:--min-map-length=5k rmax1:--repeat-max=1)
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$W"; cd "$W"
log "start 21-minmap.sh: host $(hostname), $(impg --version), $(cat $IMPGDIR/BUILD.txt), vg $(vg version | head -1), scripts $S ($(cat "$S/COMMIT")), threads $T, settings ${SETTINGS[*]}, strict '${STRICT:-}'"
printf '%s  %s\n' 0697a49b18a2063053b81a545f5c1651 $F/chrV.fa.gz 86271bb2804fef89cf8f38ab24ca0a7d $F/$P.gfa cbe6161996d1256b20db0900e76e017c $F/$P.S288C.vcf | md5sum -c
for st in "${SETTINGS[@]}"; do
  n=${st%%:*}; o=${st#*:}; D=$W/$n; mkdir -p "$D"; opt=(); [ -n "$o" ] && opt=("$o")
  if [ ! -s "$D/impg.gfa" ]; then
    t0=$(date +%s)
    impg graph --sequence-files $F/chrV.fa.gz -g "$D/impg.gfa" --temp-dir "$D" --deterministic "${opt[@]}" -t "$T" > "$D/graph.log" 2>&1
    log "$n: graph in $(($(date +%s) - t0)) s"
  fi
  grep -q "^P	$REFP	" "$D/impg.gfa" || { log "$n: no $REFP path"; exit 1; }
  log "$n (${o:-no option}): $(grep -o 'kept [0-9]* of [0-9]* alignments.*' "$D/graph.log"), GFA md5 $(md5sum < "$D/impg.gfa" | cut -c1-8), $(awk '$1 == "S" {n++; l += length($3)} END {print n " nodes, " l " bp"}' "$D/impg.gfa")"
  [ -s "$D/impg.vcf" ] || impg gfa2vcf -g "$D/impg.gfa" -r $REFP -o "$D/impg.vcf" -t "$T" > "$D/gfa2vcf.log" 2>&1
  [ -s "$D/vg-all.vcf" ] || vg deconstruct -P S288C -a -t "$T" "$D/impg.gfa" > "$D/vg-all.vcf" 2> "$D/vg-all.log"
  python3 -I "$S/yeast235/gfa_check.py" "$D/impg.gfa" $F/chrV.fa.gz > "$D/gfa.check.tsv" 2> "$D/gfa.check.log"
  python3 -I "$S/indel-concordance/bridges.py" "$D/impg.gfa" $REFP 5000 1 1000000 > "$D/bridges.all.tsv" 2> "$D/bridges.all.log"
  python3 -I "$S/indel-concordance/bridges.py" "$D/impg.gfa" $REFP 5000 $WA $WB > "$D/bridges.win.tsv" 2> "$D/bridges.win.log"
  python3 -I "$S/indel-concordance/sitewin.py" $WA $WB "$D/impg.vcf" "$D/vg-all.vcf" > "$D/sitewin.tsv"
  python3 -I "$S/indel-concordance/vcftypes.py" "$D/impg.vcf" "$D/vg-all.vcf" > "$D/vcftypes.tsv"
  log "$n: bridges $(cat "$D/bridges.all.log"), $(cat "$D/bridges.win.log"); check $(tail -1 "$D/gfa.check.tsv" | cut -f2-)"
  cat "$D/sitewin.tsv" "$D/vcftypes.tsv" >&2
  if [[ " ${STRICT:-} " == *" $n "* ]] && [ ! -s "$D/strict/strict.tsv" ]; then
    t0=$(date +%s)
    bash "$S/indel-concordance/strict-compare.sh" "$D/impg.vcf" "$D/impg.gfa" $F/$P.S288C.vcf $F/$P.gfa $F/chrV.fa.gz $REFP "$D/strict" > "$D/strict.log" 2>&1
    log "$n: strict comparison in $(($(date +%s) - t0)) s"
  fi
done
# one row per setting and caller: graph, check, bridges, largest LV=0 site, records, ALT allele types over all levels
{ printf 'setting\toption\tpaf_kept\tnodes\tnode_bp\tpaths_equal\tpaths_differ\tbridges_chrV\tbridges_window\tcaller\trecords\tlv0\tlv0_max_ref\tlv0_max_pos\twindow_lv0\tsnv\tindel\tother\n'
  for st in "${SETTINGS[@]}"; do
    n=${st%%:*}; D=$W/$n
    g=$(printf '%s\t%s\t' "${st#*:}" "$(grep -o 'kept [0-9]* of [0-9]*' "$D/graph.log" | tail -1 | awk '{print $2 "/" $4}')")
    g+=$(tail -1 "$D/gfa.check.tsv" | awk -F'\t' '{printf "%s\t%s\t%s\t%s", $2, $3, $8, $9}')
    b=$(printf '%s\t%s' "$(awk '{print $1}' "$D/bridges.all.log")" "$(awk '{print $1}' "$D/bridges.win.log")")
    for c in impg vg-all; do
      sw=$(awk -F'\t' -v f=$c.vcf '$1 == f {printf "%s\t%s\t%s\t%s\t%s", $2, $3, $4, $5, $9}' "$D/sitewin.tsv")
      ty=$(awk -F'\t' -v f="$D/$c.vcf" '$1 == f {printf "%s\t%s\t%s", $5, $6, $7}' "$D/vcftypes.tsv")
      printf '%s\t%s\t%s\t%s\t%s\t%s\n' $n "$g" "$b" "${c/impg/povu}" "$sw" "$ty"
    done
  done; } > minmap.tsv
cat minmap.tsv >&2
log "end 21-minmap.sh"
